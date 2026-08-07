# -*- coding: utf-8 -*-
"""
Created on Tue Jun 30 00:30:48 2026

@author: YiFan
"""

import pandas as pd
import numpy as np
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import train_test_split
from sklearn.metrics import classification_report
from sklearn.metrics import confusion_matrix
import os

os.chdir(r"D:\github\proteoform_barcode\OUTPUT\5_Amir_breast_cancer\V2_MEAN")

# 读取数据
# 行 = sample
# 列 = feature
all_df = pd.read_csv("library_breast_cancer_all_GO.csv", index_col=0)
# 以 cluster_id_with_mod 作为行索引
all_df = all_df.set_index("cluster_id_with_mod")

# 转置
df = all_df.T
df.index = df.index.astype(str).str.strip()
df = df[df.index.str.startswith(("Control_", "G1_"))]


# 行名前3个字符作为group
y = df.index.str.split("_").str[0]

# feature矩阵
X_scaled = df


X_train, X_test, y_train, y_test = train_test_split(
    X_scaled,
    y,
    test_size=0.4,
    random_state=66,
    stratify=y
)


# =========================
# 4. random forest
# =========================

rf = RandomForestClassifier(
    n_estimators=500,
    random_state=66 #随机
)

rf.fit(X_train, y_train)


# prediction
y_pred = rf.predict(X_test)


# =========================
# 5. evaluation
# =========================

print(classification_report(y_test, y_pred))

print(confusion_matrix(y_test, y_pred))


# =========================
# 6. feature importance
# =========================
importance_df = pd.DataFrame({
    "cluster_id_with_mod": X_scaled.columns,
    "Importance": rf.feature_importances_
})

# 按重要性排序
importance_df = importance_df.sort_values(
    "Importance",
    ascending=False
)

# 接回 annotation
importance_df = importance_df.merge(
    all_df.reset_index(),   # 如果 cluster_id_with_mod 是 index
    on="cluster_id_with_mod",
    how="left"
)

# -------------------------
# Top 100 (用于 barcode)
# -------------------------
importance_top100 = importance_df.head(100)

importance_top100.to_csv(
    "rf_feature_importance_top100_CONTROL_G1.csv",
    index=False
)

# -------------------------
# Importance > 0.01 (用于 heatmap)
# -------------------------
importance_heatmap = importance_df[
    importance_df["Importance"] > 0.01
]

importance_heatmap.to_csv(
    "rf_feature_importance_gt0.01_CONTROL_G1.csv",
    index=False
)

print("Top 100:")
print(importance_top100)

print("\nImportance > 0.01:")
print(importance_heatmap)









# =========================
# 7. 5-fold cross-validation ROC
# Plot only one representative ROC curve
# =========================

import numpy as np
import matplotlib.pyplot as plt

from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import roc_curve, auc

# X_scaled: rows = samples, columns = cluster_id_with_mod
X = X_scaled

# group should contain labels: "Control" and "G1"

cv = StratifiedKFold(
    n_splits=5,
    shuffle=True,
    random_state=66
)

aucs = []
roc_results = []

for i, (train_idx, test_idx) in enumerate(cv.split(X, y)):

    X_train = X.iloc[train_idx]
    X_test = X.iloc[test_idx]

    y_train = y[train_idx]
    y_test = y[test_idx]

    rf_cv = RandomForestClassifier(
        n_estimators=500,
        random_state=66
    )

    rf_cv.fit(X_train, y_train)

    # Make sure the probability corresponds to G1
    g1_index = list(rf_cv.classes_).index("G1")
    y_prob = rf_cv.predict_proba(X_test)[:, g1_index]

    fpr, tpr, _ = roc_curve(
        y_test,
        y_prob,
        pos_label="G1"
    )

    roc_auc = auc(fpr, tpr)
    aucs.append(roc_auc)

    roc_results.append({
        "fold": i + 1,
        "fpr": fpr,
        "tpr": tpr,
        "auc": roc_auc
    })

# Calculate mean AUC across folds
mean_auc = np.mean(aucs)
std_auc = np.std(aucs)

# Use the first fold as the representative ROC curve
rep_roc = roc_results[0]

plt.figure(figsize=(2.8,2.8))

plt.plot(
    rep_roc["fpr"],
    rep_roc["tpr"],
    lw=2.5
    #label=f"Mean AUC = {mean_auc:.3f} ± {std_auc:.3f}"
)

# Random classifier reference line
plt.plot(
    [0, 1],
    [0, 1],
    linestyle="--",
    color="gray",
    lw=1.5
)

# 标题
plt.title(
    "5-fold Cross-validation ROC",
    fontsize=10,
    fontweight="bold"
)

# 坐标轴标题
plt.xlabel(
    "False Positive Rate",
    fontsize=10,
    fontweight="bold"
)

plt.ylabel(
    "True Positive Rate",
    fontsize=10,
    fontweight="bold"
)

# 坐标轴刻度
plt.xticks(fontsize=14)
plt.yticks(fontsize=14)

# 图例
plt.legend(
    loc="lower right",
    fontsize=10,
    frameon=False
)

plt.tight_layout()

plt.savefig(
    "D:/github/proteoform_barcode/PIC/5_Amir_breast_cancer/RF_5fold_ROC_CONTROL_G1.pdf",
    dpi=300,
    bbox_inches="tight"
)

plt.show()

print("Fold AUCs:", aucs)
print(f"Mean fold AUC = {mean_auc:.3f} ± {std_auc:.3f}")