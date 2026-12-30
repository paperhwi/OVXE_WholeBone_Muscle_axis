"""Summarize target RNA detection by published cell label and original sample."""
import argparse
import gzip
import tarfile

import h5py
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix, csc_matrix

from common import ADIPOSE, DNL, GR, INPUT, MUSCLE, PANCREAS, RESULT, geo_metadata, human_info

def summarize(study, raw, depth, meta, pairs=(), groups=()):
    assert raw.index.equals(meta.index) and len(meta) and np.all(depth > 0)
    assert np.all(raw >= 0)
    log_expr = np.log1p(raw.div(depth, axis=0) * 10000)
    long = []
    joint = {}
    for a,b in pairs:
        if a in raw and b in raw:
            joint[f"{a}+{b}"] = (raw[a]>0) & (raw[b]>0)
    for name, genes in groups:
        genes = raw.columns.intersection(genes)
        joint[name] = (raw[genes]>0).any(axis=1)
    for per_sample in [True, False]:
        cols = ["cell_type", "sample"] if per_sample else ["cell_type"]
        for key, ds in meta.groupby(cols, sort=True, observed=True):
            if per_sample:
                label,sample = key
            else:
                label,sample = key[0], "all"
            frame = raw.loc[ds.index]
            base = dict(study=study,cell_type=label,sample=sample,n_profiles=len(ds),n_samples=ds["sample"].nunique())
            for gene in frame:
                positive=int((frame[gene]>0).sum())
                long.append(dict(**base,gene=gene,n_detected=positive,pct_detected=100*positive/len(ds),mean_log1p_cp10k=log_expr.loc[ds.index,gene].mean()))
            for gene, found in joint.items():
                positive = int(found.loc[ds.index].sum())
                long.append(dict(**base,gene=gene,n_detected=positive,pct_detected=100*positive/len(ds),mean_log1p_cp10k=np.nan))
    out = pd.DataFrame(long)
    out.to_csv(RESULT / f"{study}_atlas.csv",index=False)
    meta.groupby(["sample","cell_type"],observed=True).size().rename("n_profiles").to_csv(RESULT / f"{study}_sample_cells.csv")
    print(study,len(meta),meta["sample"].nunique(),meta["cell_type"].value_counts().to_dict(),flush=True)

def muscle():
    metadata = pd.read_table(INPUT/"GSE143437_DeMicheli_MuSCatlas_metadata.txt.gz", index_col=0)
    metadata = metadata.loc[metadata.injury.eq("Day 0"), ["sampleID","cell_annotation","nUMI"]]
    f = INPUT/"GSE143437_DeMicheli_MuSCatlas_rawdata.txt.gz"
    if not f.exists():
        f = INPUT/"GSE143437_targeted_raw_rows.tsv.gz"
    selected = {}
    with gzip.open(f,"rt") as stream:
        header = next(stream).strip().split("\t")
        header = [c.strip('"') for c in header]
        header_index = pd.Index(header)
        rows = header_index.get_indexer(metadata.index)
        assert (rows>=0).all(), (header[:4],metadata.index[:4].tolist())
        for line in stream:
            gene, values = line.split("\t",1)
            gene = gene.strip('"')
            if gene in MUSCLE:
                values = np.fromstring(values,sep="\t")
                offset = len(values) - len(header)
                assert offset in [-1,0]
                selected[gene] = values[rows+offset]
                if len(selected)==len(MUSCLE):
                    break
    mat = pd.DataFrame(selected,index=metadata.index)
    assert {"Sfrp2","Col6a6","Itgav","Itgb5"}.issubset(mat)
    summarize("GSE143437",mat,metadata.nUMI,metadata.rename(columns={"sampleID":"sample","cell_annotation":"cell_type"}),pairs=[("Itgav","Itgb3"),("Itgav","Itgb5"),("Tgfbr1","Tgfbr2")])

def baron():
    all_counts, all_meta, all_depth = [], [], []
    with tarfile.open(INPUT/"GSE84133_RAW.tar") as tar:
        for member in tar.getmembers():
            if "_human" not in member.name:
                continue
            donor = member.name.split("_")[1]
            with gzip.open(tar.extractfile(member),"rt") as stream:
                for block in pd.read_csv(stream,index_col=0,chunksize=256):
                    counts = block.iloc[:,2:]
                    all_counts.append(counts.loc[:,counts.columns.intersection(PANCREAS)])
                    all_depth.append(counts.sum(axis=1))
                    all_meta.append(pd.DataFrame({"sample":donor,"cell_type":block.assigned_cluster.replace({"activated_stellate":"Activated stellate","quiescent_stellate":"Quiescent stellate","alpha":"Alpha","beta":"Beta","acinar":"Acinar"})},index=block.index))
    counts = pd.concat(all_counts)
    meta = pd.concat(all_meta)
    depth = pd.concat(all_depth)
    assert counts.index.is_unique and set(meta.cell_type) >= {"Alpha","Beta","Acinar","Activated stellate","Quiescent stellate"}, meta.cell_type.unique()
    summarize("GSE84133",counts,depth,meta,pairs=[("ITGAV","ITGB5"),("TGFBR1","TGFBR2")])

def lawlor():
    info=human_info().dropna(subset="ensembl").drop_duplicates("ensembl").set_index("ensembl").Symbol
    raw = pd.read_csv(next(INPUT.glob("GSE86469*expected*")),index_col=0)
    depth = raw.sum(axis=0)
    counts = raw.loc[raw.index.map(info).isin(PANCREAS)].rename(index=info).T
    assert counts.columns.is_unique
    md = geo_metadata("GSE86469").set_index("title").loc[counts.index]
    mask=md.disease.eq("Non-Diabetic")
    meta=md.loc[mask].rename(columns={"islet unos id":"sample","cell type":"cell_type"})
    summarize("GSE86469_ND",counts.loc[mask],depth.loc[mask],meta,pairs=[("ITGAV","ITGB5"),("TGFBR1","TGFBR2")])

def h5col(data, name):
    x = data[name]
    if isinstance(x, h5py.Group):
        cat = x["categories"].asstr()[:]
        return pd.Categorical.from_codes(x["codes"][:],cat)
    return x.asstr()[:] if x.dtype.kind in ("O","S") else x[:]

def fat_reference(filename, study, selection, genes):
    with h5py.File(INPUT/filename) as f:
        obs=f["obs"]
        obs_index = h5col(obs,obs.attrs["_index"])
        metadata = pd.DataFrame({k:h5col(obs,k) for k in obs if k != obs.attrs["_index"] and getattr(obs[k],"ndim",1)==1},index=obs_index)
        study_mask=selection(metadata)
        selected = np.flatnonzero(study_mask)
        metadata=metadata.loc[study_mask].rename(columns={"donor_id":"sample"})
        assert len(metadata) and metadata["sample"].nunique()>1
        v=f["raw/var"]
        symbols = h5col(v,"feature_name")
        hits = [np.flatnonzero(symbols == gene) for gene in genes]
        assert all(len(hit)<=1 for hit in hits)
        where = np.array([hit[0] if len(hit) else -1 for hit in hits])
        found = where>=0
        matrix=f["raw/X"]
        subset = np.zeros((len(selected),found.sum()),dtype=np.float32)
        depth = np.zeros(len(selected), dtype=np.float64)
        if matrix.attrs["encoding-type"]=="csr_matrix":
            pointers=matrix["indptr"][:]
            for start in range(0,len(obs_index),4096):
                end=min(len(obs_index),start+4096)
                block = csr_matrix((matrix["data"][pointers[start]:pointers[end]],matrix["indices"][pointers[start]:pointers[end]],pointers[start:end+1]-pointers[start]),shape=(end-start,len(symbols)))
                lo,hi=np.searchsorted(selected,[start,end])
                rows=selected[lo:hi]-start
                block=block[rows]
                depth[lo:hi] = np.asarray(block.sum(axis=1)).ravel()
                subset[lo:hi] = block[:,where[found]].toarray()
        else:
            raise ValueError(matrix.attrs["encoding-type"])
    counts=pd.DataFrame(subset,index=metadata.index,columns=np.asarray(genes)[found])
    metadata["cell_type"] = metadata["author_cell_type"]
    summarize(study,counts,depth,metadata)
    return counts,depth,metadata

def adipose():
    for sex,tissue in [("female","periovarian fat pad"),("male","epididymal fat pad")]:
        fat_reference("Emont_mouse_wat.h5ad",f"GSE176171_{sex}",lambda meta:(meta.tissue==tissue)&(meta.diet_type=="normal chow diet"),["Scd1" if g=="Scd" else g for g in ADIPOSE])

def human_adipose():
    from common import orthology
    lookup = orthology().set_index("rat_symbol").human_symbol
    genes=lookup.reindex(ADIPOSE).dropna().tolist()
    genes=list(dict.fromkeys([*genes,"SCD"]))  # Rat Scd / mouse Scd1 / human SCD anchor.
    mat,depth,meta=fat_reference("Emont_human_wat.h5ad","GSE176171_human",lambda m:(m.tissue=="omental fat pad")&(m.suspension_type=="nucleus")&(m.sex=="female"),genes)
    adipo=meta.loc[meta.cell_type.eq("adipocyte")]
    abundance=mat.loc[adipo.index].groupby(adipo["sample"],observed=True).sum()
    lib=pd.Series(depth,index=meta.index).loc[adipo.index].groupby(adipo["sample"],observed=True).sum()
    donor=adipo.groupby("sample",observed=True).agg(bmi=("bmi","first"),n_profiles=("bmi","size"),surgery=("surgery","first"))
    donor.join(np.log2(.5+abundance.div(lib,axis=0)*1e6)).to_csv(RESULT/"human_vwat_adipocyte_donors.csv")
    print(donor.to_string())

if __name__ == "__main__":
    choices={"muscle":muscle,"baron":baron,"lawlor":lawlor,"adipose":adipose,"human_adipose":human_adipose}
    p=argparse.ArgumentParser()
    p.add_argument("analysis",choices=choices,nargs="+")
    for name in p.parse_args().analysis:
        choices[name]()





