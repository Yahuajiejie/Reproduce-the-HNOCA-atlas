"""
Ensembl Release 104 特征空间解析模块 (`ensembl_reference.py`)
===========================================================

对应论文 Methods Section 1 原文：
> "We harmonized all remaining datasets to a common feature space using any genes
> of the biotype 'protein_coding' or 'lncRNA' from ensembl release 104 while filling
> any genes missing in a dataset with zero counts. On average, 50% of the full gene
> space (36,842 genes) was reported in each of the constituent datasets."

本模块流式读取 `.gtf.gz` 注释文件，提取 `feature == "gene"` 且 `gene_biotype` 属于
`{'protein_coding', 'lncRNA'}` 的基因记录，生成缓存 TSV 表用于后续特征对齐与核验。
"""

from __future__ import annotations

import gzip
import logging
import re
from pathlib import Path
from typing import Iterable

import pandas as pd

_RE_GENE_ID = re.compile(r'gene_id\s+"([^"]+)"')
_RE_GENE_NAME = re.compile(r'gene_name\s+"([^"]+)"')
_RE_GENE_BIOTYPE = re.compile(r'gene_(?:bio)?type\s+"([^"]+)"')


def parse_ensembl_gtf_genes(
    gtf_gz_path: Path | str,
    allowed_biotypes: Iterable[str] = ("protein_coding", "lncRNA"),
    cache_tsv_path: Path | str | None = None,
    force_rebuild: bool = False,
    logger: logging.Logger | None = None,
) -> pd.DataFrame:
    """
    流式解析 Ensembl GTF 文件，提取指定生物型的基因特征空间基准表。

    Parameters
    ----------
    gtf_gz_path : Path | str
        `Homo_sapiens.GRCh38.104.gtf.gz` 路径（也可传入未压缩 `.gtf`）。
    allowed_biotypes : Iterable[str]
        允许保留的基因生物型，默认为 `("protein_coding", "lncRNA")`。
    cache_tsv_path : Path | str | None
        可选缓存 TSV 路径；若存在且 `force_rebuild=False` 则直接读取缓存。
    force_rebuild : bool
        是否强制重新解析 GTF。
    logger : logging.Logger | None
        日志记录器。

    Returns
    -------
    pd.DataFrame
        包含列 `ensembl_id`, `ensembl_id_versioned`, `gene_name`, `gene_biotype`,
        `chrom`, `start`, `end`, `strand`, `gene_length` 的去重基因表。
    """
    cache_path = Path(cache_tsv_path) if cache_tsv_path is not None else None
    if cache_path is not None and cache_path.exists() and not force_rebuild:
        if logger:
            logger.info("直接加载已缓存的 Ensembl 特征表: %s", cache_path)
        df_cached = pd.read_csv(cache_path, sep="\t", dtype=str)
        for col in ["start", "end", "gene_length"]:
            if col in df_cached.columns:
                df_cached[col] = pd.to_numeric(df_cached[col], errors="coerce").fillna(0).astype("int64")
        return df_cached

    gtf_path = Path(gtf_gz_path)
    if not gtf_path.exists():
        raise FileNotFoundError(f"找不到 Ensembl GTF 文件: {gtf_path}")

    allowed_set = {str(b).strip() for b in allowed_biotypes}
    if logger:
        logger.info("正在流式解析 Ensembl GTF (%s)，筛选 biotype=%s ...", gtf_path.name, sorted(allowed_set))

    opener = gzip.open if gtf_path.suffix == ".gz" else open
    records: list[dict[str, object]] = []
    seen_ids: set[str] = set()
    total_gene_lines = 0

    with opener(gtf_path, "rt", encoding="utf-8") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2] != "gene":
                continue

            total_gene_lines += 1
            attrs = parts[8]
            m_biotype = _RE_GENE_BIOTYPE.search(attrs)
            if not m_biotype:
                continue
            biotype = m_biotype.group(1)
            if biotype not in allowed_set:
                continue

            m_id = _RE_GENE_ID.search(attrs)
            if not m_id:
                continue
            gene_id_ver = m_id.group(1).strip()
            ensembl_id = gene_id_ver.split(".", 1)[0]
            if ensembl_id in seen_ids:
                continue
            seen_ids.add(ensembl_id)

            m_name = _RE_GENE_NAME.search(attrs)
            gene_name = m_name.group(1).strip() if m_name else ensembl_id

            start_pos = int(parts[3])
            end_pos = int(parts[4])
            records.append(
                {
                    "ensembl_id": ensembl_id,
                    "ensembl_id_versioned": gene_id_ver,
                    "gene_name": gene_name,
                    "gene_biotype": biotype,
                    "chrom": parts[0],
                    "start": start_pos,
                    "end": end_pos,
                    "strand": parts[6],
                    "gene_length": max(1, end_pos - start_pos + 1),
                }
            )

    df = pd.DataFrame.from_records(records)
    if logger:
        counts_by_type = df["gene_biotype"].value_counts().to_dict() if not df.empty else {}
        logger.info(
            "GTF 解析完成: 共扫描 %d 条 gene 记录 -> 提取 %d 个唯一基因 (分类统计: %s; 论文参考总数: 36,842)",
            total_gene_lines,
            len(df),
            counts_by_type,
        )

    if cache_path is not None:
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        df.to_csv(cache_path, sep="\t", index=False, encoding="utf-8")
        if logger:
            logger.info("已保存 Ensembl 104 特征空间缓存表: %s", cache_path)

    return df


def build_synthetic_ensembl_table(
    n_protein_coding: int = 40,
    n_lncrna: int = 20,
) -> pd.DataFrame:
    """
    生成用于 `--mode self_test` 的合成 Ensembl 104 参考基因表（无需下载真实 GTF）。
    """
    rows: list[dict[str, object]] = []
    idx = 1
    for i in range(n_protein_coding):
        eid = f"ENSG{idx:011d}"
        rows.append(
            {
                "ensembl_id": eid,
                "ensembl_id_versioned": f"{eid}.1",
                "gene_name": f"PCGENE{i+1}",
                "gene_biotype": "protein_coding",
                "chrom": "1",
                "start": idx * 1000,
                "end": idx * 1000 + 800,
                "strand": "+",
                "gene_length": 801,
            }
        )
        idx += 1
    for i in range(n_lncrna):
        eid = f"ENSG{idx:011d}"
        rows.append(
            {
                "ensembl_id": eid,
                "ensembl_id_versioned": f"{eid}.1",
                "gene_name": f"LNCRNA{i+1}",
                "gene_biotype": "lncRNA",
                "chrom": "2",
                "start": idx * 1000,
                "end": idx * 1000 + 500,
                "strand": "-",
                "gene_length": 501,
            }
        )
        idx += 1
    return pd.DataFrame.from_records(rows)
