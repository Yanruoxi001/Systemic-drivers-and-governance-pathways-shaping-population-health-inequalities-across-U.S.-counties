import os
import pandas as pd
import numpy as np
import warnings
import geopandas as gpd
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import mean_squared_error
from scipy.optimize import differential_evolution
from hyperopt import fmin, tpe, hp, STATUS_OK, Trials
from concurrent.futures import ProcessPoolExecutor
from functools import partial

# --- 1. 环境配置 ---
warnings.filterwarnings('ignore')

# --- 2. 路径配置 ---
BASE_PATH = r"E:\USA Health Assessment\HealthRoad\ABM"
INDEX_PATH = os.path.join(BASE_PATH, "Index_order.csv")
PHBI_PATH = os.path.join(BASE_PATH, "PHBI.csv")
SHP_PATH = r"E:\USA Health Assessment\HealthIndex\USA\USA.shp"
SAVE_PATH = os.path.join(BASE_PATH, "Agent_Results")

if not os.path.exists(SAVE_PATH): os.makedirs(SAVE_PATH)

ALL_VARS = ["AEHI", "WEHI", "SEHI", "BEHI", "MEHI", "HCHI", "SFHI", "EPHI", 
            "HEHI", "TPHI", "ASHI", "RSHI", "ELHI", "LLHI", "OSHI", "LSHI"]

# 非对称边界配置 (针对均值的变动)
VARS_CONFIG = {
    "AEHI": (-0.05, 0.20), "WEHI": (-0.05, 0.20), "SEHI": (-0.05, 0.05),
    "BEHI": (-0.05, 0.10), "HCHI": (-0.02, 0.20), "SFHI": (-0.02, 0.20), 
    "EPHI": (-0.10, 0.15), "HEHI": (-0.05, 0.15), "TPHI": (-0.05, 0.15), 
    "ELHI": (-0.02, 0.10), "OSHI": (-0.02, 0.05), "LSHI": (-0.10, 0.15)
}
ADJUSTABLE_VARS = list(VARS_CONFIG.keys())
SEARCH_BOUNDS = [VARS_CONFIG[v] for v in ADJUSTABLE_VARS]

# --- 3. 核心计算函数 ---
def get_geo_weights(target_coords, all_coords, alpha):
    dist_sq = np.sum((all_coords - target_coords)**2, axis=1)
    max_dist = np.max(dist_sq) if np.max(dist_sq) != 0 else 1.0
    weights = np.exp(-alpha * (dist_sq / max_dist)) + 1e-6
    return weights

def analyze_single_county(fips, df_all, coords_all, best_params, target_year, l1_lambda):
    county_row = df_all[(df_all['CountyFIPS'] == fips) & (df_all['Year'] == target_year)]
    if county_row.empty: return None
    county_row = county_row.iloc[0]
    
    X_all = df_all[ALL_VARS + ['Year']]
    y_all = df_all['PHBI']
    target_coords = county_row[['Long', 'Lat']].values.reshape(1, -1)
    sw = get_geo_weights(target_coords, coords_all, best_params['alpha'])
    
    local_rf = RandomForestRegressor(
        n_estimators=int(best_params['n_estimators']),
        max_depth=int(best_params['max_depth']),
        n_jobs=1, random_state=42
    )
    local_rf.fit(X_all, y_all, sample_weight=sw)
    
    base_features = county_row[ALL_VARS + ['Year']].values
    base_phbi = local_rf.predict(base_features.reshape(1, -1))[0]
    
    # 计算弹性系数
    elasticities = {}
    for var in ADJUSTABLE_VARS:
        temp_f = base_features.copy()
        idx = ALL_VARS.index(var)
        temp_f[idx] *= 1.01
        elasticities[f'Elas_{var}'] = (local_rf.predict(temp_f.reshape(1, -1))[0] - base_phbi) / 0.01

    # 目标函数 (惩罚系数 0.1)
    def obj_func(ratios):
        sim_f = base_features.copy()
        for i, var in enumerate(ADJUSTABLE_VARS):
            sim_f[ALL_VARS.index(var)] *= (1 + ratios[i])
        pred_phbi = local_rf.predict(sim_f.reshape(1, -1))[0]
        penalty = l1_lambda * base_phbi * np.sum(np.abs(ratios))
        return pred_phbi + penalty

    res = differential_evolution(obj_func, bounds=SEARCH_BOUNDS, popsize=10, maxiter=20, seed=42)
    opt_ratios = res.x
    opt_ratios[np.abs(opt_ratios) < 0.005] = 0
    
    final_f = base_features.copy()
    for i, var in enumerate(ADJUSTABLE_VARS):
        final_f[ALL_VARS.index(var)] *= (1 + opt_ratios[i])
    opt_phbi = local_rf.predict(final_f.reshape(1, -1))[0]

    # 确定 Best_Driver
    impacts = opt_ratios * [elasticities[f'Elas_{v}'] for v in ADJUSTABLE_VARS]
    best_driver_idx = np.argmin(impacts) if np.min(impacts) < 0 else 0

    out = {
        'CountyFIPS': fips,
        'Base_PHBI': base_phbi,
        'Optimized_PHBI': opt_phbi,
        'Improve_Ratio': base_phbi - opt_phbi,
        'Best_Driver': ADJUSTABLE_VARS[best_driver_idx]
    }
    out.update(elasticities)
    for i, var in enumerate(ADJUSTABLE_VARS):
        out[f'Opt_{var}'] = opt_ratios[i]
    return out

# --- 4. 主执行流 ---
if __name__ == "__main__":
    print(">>> [Phase 1] 加载数据并应用 5 年均值滞后处理...")
    df_index = pd.read_csv(INDEX_PATH).sort_values(['CountyFIPS', 'Year'])
    df_phbi = pd.read_csv(PHBI_PATH)
    
    # 核心：计算 5 年滑动平均
    df_index[ALL_VARS] = df_index.groupby('CountyFIPS')[ALL_VARS].transform(
        lambda x: x.rolling(window=5, min_periods=1).mean()
    )

    usa = gpd.read_file(SHP_PATH)
    usa['CountyFIPS'] = usa['GEOID'].astype(int)
    usa['Long'] = usa.geometry.centroid.x
    usa['Lat'] = usa.geometry.centroid.y
    spatial_df = usa[['CountyFIPS', 'Long', 'Lat']]

    df_all = pd.merge(df_index, df_phbi, on=['Year', 'CountyFIPS'], how='inner')
    df_all = pd.merge(df_all, spatial_df, on='CountyFIPS', how='inner').dropna()
    coords_all = df_all[['Long', 'Lat']].values

    print(">>> [Phase 2] 贝叶斯寻优确定 GWRF 参数...")
    def hyper_obj(p):
        m = RandomForestRegressor(n_estimators=int(p['n_estimators']), max_depth=int(p['max_depth']), n_jobs=-1)
        m.fit(df_all[ALL_VARS + ['Year']].iloc[:3000], df_all['PHBI'].iloc[:3000])
        err = mean_squared_error(df_all['PHBI'].iloc[3000:4000], m.predict(df_all[ALL_VARS + ['Year']].iloc[3000:4000]))
        return {'loss': err, 'status': STATUS_OK}

    space = {'n_estimators': hp.quniform('n_estimators', 100, 500, 50),
             'max_depth': hp.quniform('max_depth', 5, 20, 1),
             'alpha': hp.uniform('alpha', 0.1, 1.0)}
    best_p = fmin(fn=hyper_obj, space=space, algo=tpe.suggest, max_evals=10)
    print(f"最佳超参数: {best_p}")

    print(">>> [Phase 3] 多进程并行执行 (L1_Lambda=0.1)...")
    counties = df_all['CountyFIPS'].unique()
    worker = partial(analyze_single_county, df_all=df_all, coords_all=coords_all, 
                     best_params=best_p, target_year=2019, l1_lambda=0.1)

    with ProcessPoolExecutor(max_workers=os.cpu_count() - 2) as executor:
        final_list = list(executor.map(worker, counties))

    output_df = pd.DataFrame([r for r in final_list if r is not None])
    output_df.to_csv(os.path.join(SAVE_PATH, "GWRF_5YrLag_Optimization.csv"), index=False)
    print(f"\n>>> 任务圆满完成！结果已存至: {SAVE_PATH}")