import os, subprocess
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

os.makedirs("results/gwas", exist_ok=True)

fam = pd.read_csv("data/published_variants/1011GWAS_matrix.fam", sep=r"\s+", header=None, names=["FID","IID","PAT","MAT","SEX","PHENO"])
pheno = pd.read_csv("data/phenotypes/phenoMatrix_35ConditionsNormalizedByYPD.tab.gz", sep="\t")
pheno_sub = pheno[[pheno.columns[0], "YPDCAFEIN40"]].rename(columns={pheno.columns[0]: "IID"})
merged = fam[["FID", "IID"]].merge(pheno_sub, on="IID", how="inner").dropna(subset=["YPDCAFEIN40"])
merged.to_csv("results/gwas/caffeine_pheno.txt", sep="\t", index=False)
print(f"[1/4] Fenotipo YPDCAFEIN40 preparado para {len(merged)} cepas.")

subprocess.run(["plink2", "--bfile", "data/published_variants/1011GWAS_matrix", "--allow-extra-chr", "--maf", "0.05", "--geno", "0.1", "--pca", "10", "--out", "results/gwas/yeast_pca"], check=True)
subprocess.run(["plink2", "--bfile", "data/published_variants/1011GWAS_matrix", "--allow-extra-chr", "--maf", "0.05", "--geno", "0.1", "--pheno", "results/gwas/caffeine_pheno.txt", "--pheno-name", "YPDCAFEIN40", "--covar", "results/gwas/yeast_pca.eigenvec", "--covar-variance-standardize", "--glm", "hide-covar", "--out", "results/gwas/caffeine_gwas"], check=True)
print("[2/4] PCA y GWAS (PLINK2 --glm) completados.")

import gzip
with gzip.open("results/variants/cohort_filtered.vcf.gz", "rt") as vcf:
    rows = [line.split("\t")[:2] for line in vcf if not line.startswith("#")]
called_bim = pd.DataFrame(rows, columns=["CHR", "POS"])
called_bim["POS"] = called_bim["POS"].astype(int)
pub_bim = pd.read_csv("data/published_variants/1011GWAS_matrix.bim", sep="\t", header=None, names=["CHR","ID","CM","POS","A1","A2"])
rom_map = {"I":"1","II":"2","III":"3","IV":"4","V":"5","VI":"6","VII":"7","VIII":"8","IX":"9","X":"10","XI":"11","XII":"12","XIII":"13","XIV":"14","XV":"15","XVI":"16"}
called_bim["CHR"] = called_bim["CHR"].astype(str).replace(rom_map)
pub_bim["CHR"] = pub_bim["CHR"].astype(str).replace(rom_map)
overlap = called_bim.merge(pub_bim, on=["CHR", "POS"])
print(f"[3/4] Variantes llamadas (10 cepas): {len(called_bim):,} | Solapamiento con matriz publicada: {len(overlap):,}")
glm = pd.read_csv("results/gwas/caffeine_gwas.YPDCAFEIN40.glm.linear", sep="\t").dropna(subset=["P"]).copy()
glm["#CHROM"] = glm["#CHROM"].astype(str).str.replace("chr", "", case=False)
glm["LOG10P"] = -np.log10(np.clip(glm["P"].values, 1e-300, 1.0))

romans = {"I":1,"II":2,"III":3,"IV":4,"V":5,"VI":6,"VII":7,"VIII":8,"IX":9,"X":10,"XI":11,"XII":12,"XIII":13,"XIV":14,"XV":15,"XVI":16,"MT":17,"Mito":17}
glm["CHR_NUM"] = glm["#CHROM"].map(lambda c: romans[c] if c in romans else (int(c) if c.isdigit() else 99))
glm = glm.sort_values(["CHR_NUM", "POS"]).reset_index(drop=True)

offsets, ticks, tick_labels, cum = {}, [], [], 0
for chrom, grp in glm.groupby("CHR_NUM", sort=True):
    offsets[chrom] = cum
    ticks.append(cum + grp["POS"].max() / 2)
    tick_labels.append(str(grp["#CHROM"].iloc[0]))
    cum += grp["POS"].max() + 50000

glm["CUM_POS"] = glm.apply(lambda r: offsets[r["CHR_NUM"]] + r["POS"], axis=1)
bonf = -np.log10(0.05 / len(glm))

fig, axes = plt.subplots(1, 2, figsize=(15, 5.2), gridspec_kw={"width_ratios": [2.4, 1]})
for i, (chrom, grp) in enumerate(glm.groupby("CHR_NUM", sort=True)):
    axes[0].scatter(grp["CUM_POS"], grp["LOG10P"], s=6, color=["#1f77b4", "#4a90d9"][i % 2], alpha=0.8)
axes[0].axhline(bonf, color="#d62728", linestyle="--", linewidth=1.2, label=f"Bonferroni (p={0.05/len(glm):.2e})")
axes[0].set_xticks(ticks)
axes[0].set_xticklabels(tick_labels, rotation=45, fontsize=8)
axes[0].set_xlabel("Cromosoma (S288C)")
axes[0].set_ylabel("-log10(p)")
axes[0].set_title(f"GWAS Cafeína YPDCAFEIN40 (N={len(merged)}, SNPs={len(glm):,})")
axes[0].legend(loc="upper right")

obs = np.sort(glm["LOG10P"].values)[::-1]
exp = -np.log10(np.arange(1, len(obs) + 1) / (len(obs) + 1))
lambda_gc = np.median(glm["T_STAT"].dropna() ** 2) / 0.4549364
axes[1].scatter(exp, obs, s=6, color="#2ca02c", alpha=0.7)
max_v = max(exp.max(), obs.max())
axes[1].plot([0, max_v], [0, max_v], color="#d62728", linestyle="--", linewidth=1.2)
axes[1].set_xlabel("-log10(p) Esperado")
axes[1].set_ylabel("-log10(p) Observado")
axes[1].set_title(f"QQ-Plot (λ_GC = {lambda_gc:.3f})")

plt.tight_layout()
plt.savefig("results/gwas/manhattan_qq_caffeine.png", dpi=200)

top = glm.sort_values("P").head(20)[["#CHROM", "POS", "ID", "A1", "BETA", "SE", "T_STAT", "P", "LOG10P"]]
top.to_csv("results/gwas/top20_snps_caffeine.tsv", sep="\t", index=False)
print("[4/4] Gráfica guardada en results/gwas/manhattan_qq_caffeine.png\n")
print(top.head(10).to_string(index=False))
