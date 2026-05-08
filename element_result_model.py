import pandas as pd
import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt
from sklearn.ensemble import RandomForestRegressor
from sklearn.model_selection import train_test_split
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import r2_score, mean_squared_error, mean_absolute_error
from scipy.stats import pearsonr
import joblib
import sys
import os

# ===== 参数获取 =====
csv_file = sys.argv[1]            # 输入CSV
output_prefix = sys.argv[2]       # 输出路径前缀

# ===== 读取数据 =====
df = pd.read_csv(csv_file)
print(f"📄 输入记录数: {len(df)}")

# ===== 特征列 & 标签列 =====
features = ["branchpoint_score", "PPT_score", "ESE_ESS_score", "5ss_Score", "3ss_Score"]
target = "Predicted_Splicing_Rate"

X = df[features]
y = df[target]

# ===== 归一化 & 拆分 =====
scaler = StandardScaler()
X_scaled = scaler.fit_transform(X)

X_train, X_test, y_train, y_test = train_test_split(X_scaled, y, test_size=0.2, random_state=42)

# ===== 训练模型 =====
model = RandomForestRegressor(n_estimators=150, random_state=42)
model.fit(X_train, y_train)

# ===== 保存模型和Scaler =====
joblib.dump(model, f"{output_prefix}_model.pkl")
joblib.dump(scaler, f"{output_prefix}_scaler.pkl")

# ===== 模型评估 =====
y_pred = model.predict(X_test)
r2 = r2_score(y_test, y_pred)
rmse = mean_squared_error(y_test, y_pred) ** 0.5
mae = mean_absolute_error(y_test, y_pred)
pearson_r, p_val = pearsonr(y_test, y_pred)

print(f"\n=== 模型评估 ===")
print(f"R²: {r2:.4f}")
print(f"MAE: {mae:.4f}")
print(f"RMSE: {rmse:.4f}")
print(f"Pearson r: {pearson_r:.4f}, p = {p_val:.1e}")

# ===== 特征重要性图 =====
importances = model.feature_importances_
feat_df = pd.DataFrame({"Feature": features, "Importance": importances})
feat_df = feat_df.sort_values("Importance", ascending=False)

plt.figure(figsize=(8, 5))
sns.barplot(data=feat_df, y="Feature", x="Importance", palette="viridis")
plt.title("Feature Importance")
plt.tight_layout()
plt.savefig(f"{output_prefix}_importance.png", dpi=300)
plt.close()

# ===== 残差图 =====
residuals = y_test - y_pred
plt.figure(figsize=(6, 5))
sns.scatterplot(x=y_test, y=y_pred, alpha=0.6)
plt.plot([0, 1], [0, 1], 'r--')
plt.xlabel("True")
plt.ylabel("Predicted")
plt.title(f"Residual Plot (r = {pearson_r:.3f})")
plt.tight_layout()
plt.savefig(f"{output_prefix}_residual_scatter.png", dpi=300)
plt.close()

# ===== 全体预测残差计算 =====
df_feat = df.copy()
X_scaled_all = scaler.transform(X)
df_feat["Predicted"] = model.predict(X_scaled_all)
df_feat["Residual"] = df_feat[target] - df_feat["Predicted"]

# ===== 单特征残差 =====
for col in features:
    X_single = df[[col]].values
    X_single_scaled = scaler.fit_transform(X_single)
    model_single = RandomForestRegressor(n_estimators=150, random_state=42)
    model_single.fit(X_single_scaled, y)
    pred_single = model_single.predict(X_single_scaled)
    df_feat[f"Residual_{col}"] = y - pred_single

# ===== 残差分布图 + 分界线 =====
plt.figure(figsize=(8, 5))
sns.histplot(df_feat["Residual"], bins=50, kde=True, color='skyblue')
q_low = df_feat["Residual"].quantile(0.025)
q_high = df_feat["Residual"].quantile(0.975)
plt.axvline(q_low, color='red', linestyle='--', label='2.5% cutoff')
plt.axvline(q_high, color='red', linestyle='--', label='97.5% cutoff')
plt.title("Residual Distribution (Two-tailed 5%)")
plt.legend()
plt.tight_layout()
plt.savefig(f"{output_prefix}_residual_distribution.png", dpi=300)
plt.close()

# ===== 提取极端 & 中间 intron =====
df_extreme = df_feat[(df_feat["Residual"] < q_low) | (df_feat["Residual"] > q_high)]
df_center = df_feat[(df_feat["Residual"] >= q_low) & (df_feat["Residual"] <= q_high)]

df_extreme.to_csv(f"{output_prefix}_residual_extreme_5percent.csv", index=False)
df_center.to_csv(f"{output_prefix}_residual_center_95percent.csv", index=False)

# ===== 最优单特征分析图 =====
def get_best_feature(row):
    abs_vals = row[[f"Residual_{f}" for f in features]].abs()
    return abs_vals.idxmin().replace("Residual_", "")

df_extreme["Best_Feature"] = df_extreme.apply(get_best_feature, axis=1)
plt.figure(figsize=(8, 5))
sns.countplot(data=df_extreme, x="Best_Feature", palette="Set2")
plt.title("极端5% intron 中残差最小的特征来源")
plt.xlabel("特征名称")
plt.ylabel("intron数量")
plt.xticks(rotation=30)
plt.tight_layout()
plt.savefig(f"{output_prefix}_extreme_feature_stat.png", dpi=300)
plt.close()

# ===== 完成信息输出 =====
print(f"\n📁 模型已保存至: {output_prefix}_model.pkl")
print(f"📈 残差分布图: {output_prefix}_residual_distribution.png")
print(f"📊 特征重要性图: {output_prefix}_importance.png")
print(f"📈 残差散点图: {output_prefix}_residual_scatter.png")
print(f"📤 极端5%: {output_prefix}_residual_extreme_5percent.csv")
print(f"📤 中间95%: {output_prefix}_residual_center_95percent.csv")
print(f"📤 极端特征统计图: {output_prefix}_extreme_feature_stat.png")
