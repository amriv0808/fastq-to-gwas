import gzip
import pandas as pd

genes = []
with gzip.open("data/ref/Saccharomyces_cerevisiae.R64-1-1.gff3.gz", "rt") as f:
    for line in f:
        if line.startswith("#"):
            continue
        parts = line.strip().split("\t")
        if len(parts) >= 9 and parts[2] == "gene":
            chrom = parts[0].replace("chr", "")
            start, end, strand = int(parts[3]), int(parts[4]), parts[6]
            attrs = dict(item.split("=", 1) for item in parts[8].split(";") if "=" in item)
            gene_id = attrs.get("ID", "").replace("gene:", "")
            gene_name = attrs.get("Name", gene_id)
            desc = attrs.get("description", "").split("[")[0].strip()
            genes.append((chrom, start, end, strand, gene_id, gene_name, desc))

genes_df = pd.DataFrame(genes, columns=["CHR", "START", "END", "STRAND", "GENE_ID", "GENE_NAME", "DESCRIPTION"])
rom_map = {"I":"1","II":"2","III":"3","IV":"4","V":"5","VI":"6","VII":"7","VIII":"8",
           "IX":"9","X":"10","XI":"11","XII":"12","XIII":"13","XIV":"14","XV":"15","XVI":"16"}
genes_df["CHR_NUM"] = genes_df["CHR"].replace(rom_map)

top = pd.read_csv("results/gwas/top20_snps_caffeine.tsv", sep="\t")
top["CHR_NUM"] = top["#CHROM"].astype(str).replace(rom_map)

annotated = []
for _, r in top.iterrows():
    c, pos = r["CHR_NUM"], int(r["POS"])
    sub = genes_df[genes_df["CHR_NUM"] == c].copy()
    inside = sub[(sub["START"] <= pos) & (sub["END"] >= pos)]
    if not inside.empty:
        g = inside.iloc[0]
        rel, dist = "Intragénico", 0
    else:
        sub["DIST"] = sub.apply(lambda x: min(abs(pos - x["START"]), abs(pos - x["END"])), axis=1)
        g = sub.sort_values("DIST").iloc[0]
        rel, dist = "Intergénico / Promotor", int(g["DIST"])
    annotated.append({
        "Cromosoma": r["#CHROM"], "POS": pos, "ID": r["ID"], "P": f"{r['P']:.2e}",
        "Gen_ID": g["GENE_ID"], "Gen": g["GENE_NAME"], "Ubicacion": rel,
        "Distancia_pb": dist, "Descripcion": g["DESCRIPTION"]
    })

out_df = pd.DataFrame(annotated)
out_df.to_csv("results/gwas/annotated_candidate_genes.tsv", sep="\t", index=False)
print(out_df[["Cromosoma", "POS", "ID", "P", "Gen", "Gen_ID", "Ubicacion"]].head(10).to_string(index=False))
