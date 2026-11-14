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


from sklearn.metrics import accuracy_score, roc_auc_score, confusion_matrix
from statsmodels.stats.proportion import proportion_confint

# ========================================
# Holdout validation: sample assignments,
# class counts, confusion matrix, 95% CI
# ========================================

# 1. Sample assignments
assignments = pd.concat([
    pd.DataFrame({
        "Sample": X_train.index,
        "Group": np.asarray(y_train),
        "Set": "Training"
    }),
    pd.DataFrame({
        "Sample": X_test.index,
        "Group": np.asarray(y_test),
        "Set": "Holdout test"
    })
], ignore_index=True)

assignments = assignments.sort_values(
    ["Set", "Group", "Sample"]
)

assignments.to_csv(
    "RF_holdout_sample_assignments.csv",
    index=False
)

class_counts = pd.crosstab(
    assignments["Set"],
    assignments["Group"]
).reindex(
    index=["Training", "Holdout test"],
    columns=["Control", "G1"],
    fill_value=0
)

class_counts["Total"] = class_counts.sum(axis=1)
class_counts.to_csv("RF_holdout_class_counts.csv")

print("\nSample assignments:")
print(assignments.to_string(index=False))
print("\nClass counts:")
print(class_counts)

# 2. Confusion matrix
labels = ["Control", "G1"]

cm = confusion_matrix(y_test, y_pred, labels=labels)

cm_df = pd.DataFrame(
    cm,
    index=["Actual Control", "Actual G1"],
    columns=["Predicted Control", "Predicted G1"]
)

cm_df.to_csv("RF_holdout_confusion_matrix.csv")

print("\nHoldout confusion matrix:")
print(cm_df)

# 3. Accuracy and Wilson 95% CI
n_test = len(y_test)
n_correct = np.sum(np.asarray(y_test) == y_pred)
accuracy = accuracy_score(y_test, y_pred)

acc_low, acc_high = proportion_confint(
    count=n_correct,
    nobs=n_test,
    alpha=0.05,
    method="wilson"
)

# 4. Holdout AUC and stratified bootstrap CI
g1_index = list(rf.classes_).index("G1")
y_prob = rf.predict_proba(X_test)[:, g1_index]

y_binary = (np.asarray(y_test) == "G1").astype(int)
holdout_auc = roc_auc_score(y_binary, y_prob)

rng = np.random.default_rng(66)
boot_aucs = []

control_idx = np.where(y_binary == 0)[0]
g1_idx = np.where(y_binary == 1)[0]

for _ in range(5000):
    idx = np.concatenate([
        rng.choice(control_idx, len(control_idx), replace=True),
        rng.choice(g1_idx, len(g1_idx), replace=True)
    ])
    boot_aucs.append(
        roc_auc_score(y_binary[idx], y_prob[idx])
    )

auc_low, auc_high = np.percentile(
    boot_aucs, [2.5, 97.5]
)

metrics = pd.DataFrame([{
    "N_test": n_test,
    "N_correct": n_correct,
    "Accuracy": accuracy,
    "Accuracy_CI_low": acc_low,
    "Accuracy_CI_high": acc_high,
    "AUC": holdout_auc,
    "AUC_CI_low": auc_low,
    "AUC_CI_high": auc_high
}])

metrics.to_csv("RF_holdout_metrics_CI.csv", index=False)

print(f"\nHoldout accuracy: {accuracy:.3f}")
print(f"95% Wilson CI: [{acc_low:.3f}, {acc_high:.3f}]")
print(f"Holdout AUC: {holdout_auc:.3f}")
print(f"95% Bootstrap AUC CI: [{auc_low:.3f}, {auc_high:.3f}]")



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

from sklearn.metrics import accuracy_score

fold_metrics = []
cv_assignments = []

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
    y_pred_cv = rf_cv.predict(X_test)

    fold_metrics.append({
        "Fold": i + 1,
        "Control_n": np.sum(np.asarray(y_test) == "Control"),
        "G1_n": np.sum(np.asarray(y_test) == "G1"),
        "Accuracy": accuracy_score(y_test, y_pred_cv)
    })

    for sample, group in zip(X_test.index, y_test):
        cv_assignments.append({
            "Fold": i + 1,
            "Sample": sample,
            "Group": group
        })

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
    
for row, fold_auc in zip(fold_metrics, aucs):
    row["AUC"] = fold_auc

pd.DataFrame(fold_metrics).to_csv(
    "RF_5fold_metrics.csv", index=False
)

pd.DataFrame(cv_assignments).to_csv(
    "RF_5fold_sample_assignments.csv", index=False
)



# Calculate mean AUC across folds
mean_auc = np.mean(aucs)
std_auc = np.std(aucs)


# Mean ROC curve across five folds
mean_fpr = np.linspace(0, 1, 100)
interpolated_tprs = []

for result in roc_results:
    interp_tpr = np.interp(
        mean_fpr,
        result["fpr"],
        result["tpr"]
    )
    interp_tpr[0] = 0.0
    interpolated_tprs.append(interp_tpr)

mean_tpr = np.mean(interpolated_tprs, axis=0)
mean_tpr[-1] = 1.0

plt.figure(figsize=(2.8, 2.8))

# Individual fold ROC curves
for result in roc_results:
    plt.plot(
        result["fpr"],
        result["tpr"],
        lw=1,
        color="skyblue",
        alpha=0.3
    )

# Mean ROC curve
plt.plot(
    mean_fpr,
    mean_tpr,
    color="skyblue",
    lw=2.5,
    label=f"Mean AUC = {mean_auc:.3f} ± {std_auc:.3f}"
)

# Random classifier reference line
plt.plot(
    [0, 1],
    [0, 1],
    linestyle="--",
    color="gray",
    lw=1.5
)

plt.title(
    "5-fold Cross-validation ROC",
    fontsize=10,
    fontweight="bold"
)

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

plt.xticks(fontsize=14)
plt.yticks(fontsize=14)

plt.legend(
    loc="lower right",
    fontsize=6,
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
