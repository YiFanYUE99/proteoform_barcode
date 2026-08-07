# -*- coding: utf-8 -*-
"""
Created on Thu Jul  2 01:27:04 2026

@author: YiFan
"""
# Reads PNG images whose names start with Control or G1, crops and resizes them, 
# converts RGB intensity profiles into feature vectors, 
# applies PCA, 
# performs hierarchical clustering, 
# and saves both a CSV cluster table and a dendrogram image.
import os
from PIL import Image
import pandas as pd
import numpy as np
from sklearn.preprocessing import StandardScaler
from sklearn.cluster import AgglomerativeClustering
from scipy.cluster.hierarchy import linkage, dendrogram
from scipy.spatial.distance import pdist, squareform
import matplotlib.pyplot as plt

input_dir = r"D:\github\proteoform_barcode\PIC\5_Amir_breast_cancer\V2_MEAN\png"
output_dir =  r"D:\github\proteoform_barcode\PIC\5_Amir_breast_cancer\clustering\Control_G1"
os.makedirs(output_dir, exist_ok=True)

profile_length = 800
resize_height = 200

records = []
features = []

for file in os.listdir(input_dir):
    file_lower = file.lower()

    if not file_lower.endswith(".png"):
        continue

    if not (
        file_lower.startswith("control")
        or file_lower.startswith("g1")
    ):
        continue

    path = os.path.join(input_dir, file)

    try:
        img = Image.open(path).convert("RGB")

        # no crop: resize the full image directly
        img = img.resize((profile_length, resize_height))

        arr = np.array(img).astype(float)

        # white -> 0, darker/color pixels -> larger values
        arr = 255 - arr

        r_profile = arr[:, :, 0].sum(axis=0)
        g_profile = arr[:, :, 1].sum(axis=0)
        b_profile = arr[:, :, 2].sum(axis=0)

        feature = np.concatenate([
            r_profile,
            g_profile,
            b_profile
        ])

        # standardize each image profile itself
        if feature.std() > 0:
            feature = (feature - feature.mean()) / feature.std()

        records.append({
            "file": file,
            "path": path
        })

        features.append(feature)

    except Exception as e:
        print("Failed:", file, e)

df = pd.DataFrame(records)
X = np.vstack(features)

print("Number of files used:", len(df))
print(sorted(df["file"].tolist()))

# standardize each pixel-position feature across samples
X_scaled = StandardScaler().fit_transform(X)

# no PCA: directly calculate correlation distance from RGB profiles
dist_vec = pdist(X_scaled, metric="correlation")
dist_mat = squareform(dist_vec)

# hierarchical clustering
Z = linkage(dist_vec, method="average")

model = AgglomerativeClustering(
    n_clusters=2,
    metric="precomputed",
    linkage="average"
)

df["cluster"] = model.fit_predict(dist_mat)




plt.figure(figsize=(140 / 25.4, 270 / 25.4))

d = dendrogram(
    Z,
    labels=df["file"].tolist(),
    orientation="right",
    leaf_font_size=14,
    color_threshold=1.0
)

ax = plt.gca()

for label, color in zip(
    ax.get_yticklabels(),
    d["leaves_color_list"]
):
    label.set_color(color)

plt.xticks(fontsize=16)
plt.yticks(fontsize=10, rotation=40)

plt.tight_layout()

out_dendrogram = os.path.join(
    output_dir,
    "Control_G1_rgb_clustering.pdf"
)

plt.savefig(
    out_dendrogram,
    dpi=300,
    bbox_inches="tight"
)

plt.close()

print("Saved:", out_dendrogram)