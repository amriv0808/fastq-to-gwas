import re
import pandas as pd

# 1. Leer ncbi_sra_runinfo.csv y extraer el código de 3 letras desde LibraryName (ej. BCM_AAAOSW_r1 -> AAA)
sra = pd.read_csv("data/phenotypes/ncbi_sra_runinfo.csv")
sra["canonical_id"] = sra["LibraryName"].astype(str).str.extract(r"BCM_([A-Z]{3})")
sra = sra.dropna(subset=["canonical_id"])
run_to_cid = dict(zip(sra["Run"], sra["canonical_id"]))

# 2. Cargar fenotipos y .fam publicado
pheno = pd.read_csv("data/phenotypes/phenoMatrix_35ConditionsNormalizedByYPD.tab.gz", sep="\t")
pheno_id_col = pheno.columns[0]
valid_pheno = set(pheno.dropna(subset=["YPDCAFEIN40"])[pheno_id_col].astype(str))
fam_ids = set(pd.read_csv("data/published_variants/1011GWAS_matrix.fam", sep=r"\s+", header=None)[0].astype(str))
valid_ids = valid_pheno & fam_ids

# 3. Cruzar con ENA (solo PAIRED, 1 corrida por muestra, ordenadas de menor a mayor tamaño)
ena = pd.read_csv("data/phenotypes/ena_erp014555_aliases.tsv", sep="\t")
run_counts = ena["sample_accession"].value_counts()
single = ena[
    (ena["library_layout"] == "PAIRED") &
    (ena["sample_accession"].map(run_counts) == 1) &
    (ena["fastq_ftp"].notna())
].copy()

single["canonical_id"] = single["run_accession"].map(run_to_cid)
single["total_bytes"] = single["fastq_bytes"].apply(
    lambda x: sum(int(b) for b in str(x).split(";") if b.isdigit())
)

matched = (
    single[single["canonical_id"].isin(valid_ids)]
    .sort_values("total_bytes")
    .drop_duplicates(subset=["canonical_id"])
    .head(10)
)

# 4. Generar config/sample_id_mapping.tsv y config/samples.tsv
rows_map, rows_samples = [], []
for _, r in matched.iterrows():
    cid = r["canonical_id"]
    urls = ["https://" + u for u in r["fastq_ftp"].split(";")]
    rows_map.append({
        "canonical_id": cid,
        "phenotype_id": cid,
        "run_accession": r["run_accession"],
        "published_vcf_id": cid
    })
    rows_samples.append({
        "sample_id": cid,
        "sample_accession": r["sample_accession"],
        "run_accession": r["run_accession"],
        "fastq_1": f"data/raw/{cid}_1.fastq.gz",
        "fastq_2": f"data/raw/{cid}_2.fastq.gz",
        "fastq_1_url": urls[0],
        "fastq_2_url": urls[1],
        "size_mb": round(r["total_bytes"] / 1e6, 1)
    })

df_map = pd.DataFrame(rows_map)
df_samp = pd.DataFrame(rows_samples)

df_map.to_csv("config/sample_id_mapping.tsv", sep="\t", index=False)
df_samp.drop(columns=["size_mb"]).to_csv("config/samples.tsv", sep="\t", index=False)

print(df_samp[["sample_id", "sample_accession", "run_accession", "size_mb"]].to_string(index=False))
print(f"\nTotal descarga estimada para las 10 cepas: {round(df_samp['size_mb'].sum()/1024, 2)} GB")
