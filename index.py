"""Gene Explorer API (FastAPI). Entry point for Vercel: the FastAPI object is named `app`. Read-only: it only ever SELECTs from the database."""
import csv
import re
import io
import os
import ssl
from functools import lru_cache
from pathlib import Path
from typing import Optional

try:  # lets you test on your own computer with a .env file; harmless on Vercel
    from dotenv import load_dotenv
    load_dotenv()
except ImportError:
    pass

from fastapi import FastAPI, HTTPException, Query, Request
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import JSONResponse, Response
from sqlalchemy import Float, Integer, String, Text, create_engine, func, or_, select
from sqlalchemy.engine import URL
from sqlalchemy.exc import SQLAlchemyError
from sqlalchemy.orm import DeclarativeBase, Mapped, Session, mapped_column
from sqlalchemy.pool import NullPool


class Base(DeclarativeBase):
    pass


class Gene(Base):
    __tablename__ = "genes"
    id: Mapped[int] = mapped_column(Integer, primary_key=True, autoincrement=True)
    cancer_type: Mapped[str] = mapped_column(String(255), index=True)
    tissue_type: Mapped[str] = mapped_column(String(255))
    gene_symbol: Mapped[str] = mapped_column(String(50), index=True)
    molecular_classification: Mapped[Optional[str]] = mapped_column(String(255))
    functional_classification: Mapped[Optional[str]] = mapped_column(String(255))
    regulatory_state: Mapped[Optional[str]] = mapped_column(String(100))
    expression_level: Mapped[Optional[str]] = mapped_column(String(100))
    cell_fate_outcome: Mapped[Optional[str]] = mapped_column(String(500))
    cell_fate_category: Mapped[Optional[str]] = mapped_column(String(50))
    pathway_involved: Mapped[Optional[str]] = mapped_column(String(500))
    evidence_status: Mapped[Optional[str]] = mapped_column(String(20))
    evidence_source: Mapped[Optional[str]] = mapped_column(Text)
    evidence_type: Mapped[Optional[str]] = mapped_column(String(30))   # cell_line, animal_model, patient_tissue, review, mixed
    evidence_omics: Mapped[Optional[str]] = mapped_column(String(30))  # bulk, single_cell, not_stated
    disease_category: Mapped[Optional[str]] = mapped_column(String(40))  # Cancer, Genetic disorder, Non-disease model

    def to_dict(self):
        return {c.name: getattr(self, c.name) for c in self.__table__.columns}


class Expression(Base):
    """GTEx (normal) and TCGA (tumour) expression summaries from UCSC Xena: log2(norm_count + 1)."""
    __tablename__ = "expression_summary"
    id: Mapped[int] = mapped_column(Integer, primary_key=True, autoincrement=True)
    gene_symbol: Mapped[str] = mapped_column(String(50), index=True)
    source: Mapped[str] = mapped_column(String(10))
    group_name: Mapped[str] = mapped_column(String(255))
    sample_class: Mapped[str] = mapped_column(String(20))
    n_samples: Mapped[int] = mapped_column(Integer)
    median_log2: Mapped[Optional[float]] = mapped_column(Float)
    mean_log2: Mapped[Optional[float]] = mapped_column(Float)
    q25_log2: Mapped[Optional[float]] = mapped_column(Float)
    q75_log2: Mapped[Optional[float]] = mapped_column(Float)


class CancerMap(Base):
    """Which TCGA tumour group(s) and GTEx tissue(s) belong to each cancer type in the database."""
    __tablename__ = "cancer_type_map"
    id: Mapped[int] = mapped_column(Integer, primary_key=True, autoincrement=True)
    cancer_type: Mapped[str] = mapped_column(String(255), index=True)
    source: Mapped[str] = mapped_column(String(10))  # TCGA, GTEx, or NONE (no match)
    group_name: Mapped[str] = mapped_column(String(255))
    sample_class: Mapped[str] = mapped_column(String(20))
    confidence: Mapped[Optional[str]] = mapped_column(String(10))
    note: Mapped[Optional[str]] = mapped_column(Text)


def _flag(name, default="true"):
    return os.getenv(name, default).strip().lower() not in ("false", "0", "no", "")


@lru_cache(maxsize=2)
def get_engine(with_database: bool = True):
    """Builds the database connection from environment variables (never from code)."""
    url = os.getenv("DATABASE_URL")  # optional override, used for local testing
    connect_args = {}
    if not url:
        url = URL.create(
            "mariadb+pymysql",
            username=os.environ["DB_USER"],
            password=os.environ["DB_PASSWORD"],
            host=os.environ["DB_HOST"],
            port=int(os.getenv("DB_PORT", "3306")),
            database=os.environ["DB_NAME"] if with_database else None,
            query={"charset": "utf8mb4"},
        )
        connect_args["connect_timeout"] = 20  # the serverless DB can take a moment to wake up
        if _flag("DB_SSL"):
            ctx = ssl.create_default_context(cafile=os.getenv("DB_SSL_CA") or None)
            if not _flag("DB_SSL_VERIFY"):
                ctx.check_hostname = False
                ctx.verify_mode = ssl.CERT_NONE
            connect_args["ssl"] = ctx
    return create_engine(url, poolclass=NullPool, connect_args=connect_args)


app = FastAPI(
    title="Cell Fate Database API",
    version="1.0",
    description=("Read-only API for the Cell Fate Database (cancer, and later other disorders): genes, cancer types, cell-fate outcomes, evidence, "
                 "and RNA-seq expression (TCGA tumour vs GTEx normal, from UCSC Xena). "
                 "Expression values are log2(norm_count + 1). No login or key is needed."))
# The API only reads data, so any website or script may call it.
app.add_middleware(CORSMiddleware, allow_origins=["*"], allow_methods=["GET"], allow_headers=["*"])


@app.exception_handler(SQLAlchemyError)
async def db_error(_: Request, exc: SQLAlchemyError):
    # Friendly message; details stay out of the response so nothing sensitive leaks.
    return JSONResponse(status_code=503, content={
        "detail": "The database is unavailable or waking up. Please try again in a few seconds."})


def _like(text: str) -> str:
    return "%" + text.replace("\\", "\\\\").replace("%", "\\%").replace("_", "\\_") + "%"


@app.get("/api/health")
def health():
    with Session(get_engine()) as s:
        return {"status": "ok", "genes": s.scalar(select(func.count(Gene.id)))}


@app.get("/api/filters")
def filters():
    """The distinct values you can filter on."""
    cols = ["disease_category", "cancer_type", "cell_fate_category", "functional_classification", "regulatory_state",
            "expression_level", "evidence_type"]
    with Session(get_engine()) as s:
        return {c: [v for v in s.scalars(select(getattr(Gene, c)).distinct().order_by(getattr(Gene, c))) if v]
                for c in cols}


@app.get("/api/genes")
def list_genes(
    q: Optional[str] = Query(None, description="Search gene, tissue, pathway, fate, classification"),
    cancer_type: Optional[str] = None,
    cell_fate_category: Optional[str] = None,
    functional_classification: Optional[str] = None,
    regulatory_state: Optional[str] = None,
    expression_level: Optional[str] = None,
    evidence_status: Optional[str] = None,
    evidence_type: Optional[str] = None,
    disease_category: Optional[str] = None,
    limit: int = Query(500, ge=1, le=500),
    offset: int = Query(0, ge=0),
):
    stmt = select(Gene)
    if q:
        pat = _like(q.strip())
        stmt = stmt.where(or_(*[getattr(Gene, c).ilike(pat, escape="\\") for c in (
            "gene_symbol", "cancer_type", "tissue_type", "molecular_classification", "functional_classification",
            "cell_fate_outcome", "cell_fate_category", "pathway_involved", "disease_category")]))
    for col, val in (("cancer_type", cancer_type), ("cell_fate_category", cell_fate_category),
                     ("functional_classification", functional_classification),
                     ("regulatory_state", regulatory_state),
                     ("expression_level", expression_level),
                     ("evidence_status", evidence_status),
                     ("evidence_type", evidence_type),
                     ("disease_category", disease_category)):
        if val:
            stmt = stmt.where(getattr(Gene, col) == val)
    with Session(get_engine()) as s:
        total = s.scalar(select(func.count()).select_from(stmt.subquery()))
        rows = s.scalars(stmt.order_by(Gene.gene_symbol, Gene.id).limit(limit).offset(offset)).all()
        return {"total": total, "items": [r.to_dict() for r in rows]}


@app.get("/api/genes/symbol/{symbol}")
def genes_by_symbol(symbol: str):
    with Session(get_engine()) as s:
        rows = s.scalars(select(Gene).where(func.upper(Gene.gene_symbol) == symbol.upper())
                         .order_by(Gene.id)).all()
        if not rows:
            raise HTTPException(404, f"No gene with symbol '{symbol}'")
        return [r.to_dict() for r in rows]


# ---- RNA-seq: tumour (TCGA) vs normal (GTEx) ------------------------------------------------
# PROVISIONAL RULE (to be confirmed by the supervisor): a gene is "high" when the tumour median is at least
# 2-fold (1 log2 unit) above the matching GTEx normal tissue, "low" when at least 2-fold below, else "similar".
FOLD_LOG2 = 1.0
RULE_TEXT = ("high = tumour median at least 2-fold (1 log2 unit) above GTEx normal; "
             "low = at least 2-fold below; otherwise similar. Provisional rule.")


def _load_expression(s, genes=None):
    """Reads the cancer-type map and the expression rows once, so many entries can be computed without many queries."""
    maps = {}
    for m in s.scalars(select(CancerMap)):
        maps.setdefault(m.cancer_type, []).append(m)
    stmt = select(Expression)
    if genes is not None:
        stmt = stmt.where(Expression.gene_symbol.in_(list(genes)))
    idx = {}
    for e in s.scalars(stmt):
        idx[(e.gene_symbol, e.source, e.group_name, e.sample_class)] = {
            "source": e.source, "group": e.group_name, "class": e.sample_class, "n": e.n_samples,
            "median": e.median_log2, "q25": e.q25_log2, "q75": e.q75_log2}
    return maps, idx


def _wmean(rows):
    n = sum(r["n"] for r in rows)
    return sum(r["median"] * r["n"] for r in rows) / n if n else None


def _summarise(maps, idx, gene, cancer_type):
    """Tumour vs normal for one gene in one cancer type, or None when there is no TCGA/GTEx match."""
    ms = maps.get(cancer_type) or []
    tcga = [m.group_name for m in ms if m.source == "TCGA"]
    gtex = [m.group_name for m in ms if m.source == "GTEx"]
    if not tcga:
        note = next((m.note for m in ms if m.source == "NONE"), None)
        return {"mapped": False, "reason": note or "This cancer type has not been matched to a TCGA cohort."}
    get = lambda src, grp, cls: idx.get((gene.upper(), src, grp, cls))
    tumour = [r for r in (get("TCGA", g, "tumour") for g in tcga) if r]
    matched = [r for r in (get("TCGA", g, "matched_normal") for g in tcga) if r]
    normal = [r for r in (get("GTEx", g, "normal") for g in gtex) if r]
    t, n = _wmean(tumour), _wmean(normal)
    diff = None if t is None or n is None else t - n
    call = None if diff is None else ("high" if diff >= FOLD_LOG2 else "low" if diff <= -FOLD_LOG2 else "similar")
    return {"mapped": True, "confidence": ms[0].confidence, "match_note": ms[0].note,
            "tumour": tumour, "matched_normal": matched, "normal": normal,
            "tumour_median_log2": None if t is None else round(t, 3),
            "normal_median_log2": None if n is None else round(n, 3),
            "difference_log2": None if diff is None else round(diff, 3), "call": call, "rule": RULE_TEXT}


@app.get("/api/genes/{gene_id}/expression")
def gene_expression(gene_id: int):
    """GTEx normal vs TCGA tumour expression for one entry (its gene in its cancer type)."""
    with Session(get_engine()) as s:
        row = s.get(Gene, gene_id)
        if not row:
            raise HTTPException(404, "Gene entry not found")
        maps, idx = _load_expression(s, [row.gene_symbol.upper()])
    return {"gene_symbol": row.gene_symbol, "cancer_type": row.cancer_type,
            "unit": "log2(norm_count + 1), RSEM, from UCSC Xena TCGA TARGET GTEx",
            **_summarise(maps, idx, row.gene_symbol, row.cancer_type)}


# ---- Pan-cancer view: every TCGA cancer type, including ones with no entry in the database --------------
# TCGA tumour group (as named in the Xena data) -> (TCGA code, matching GTEx normal tissue(s), match quality, note)
PAN_PAIRS = {
    "Acute Myeloid Leukemia": ("LAML", ["Whole Blood"], "medium", "GTEx has no bone marrow; whole blood is a rough normal."),
    "Adrenocortical Cancer": ("ACC", ["Adrenal Gland"], "high", ""),
    "Bladder Urothelial Carcinoma": ("BLCA", ["Bladder"], "high", "Small GTEx bladder group."),
    "Brain Lower Grade Glioma": ("LGG", ["Brain - Cortex"], "medium", ""),
    "Breast Invasive Carcinoma": ("BRCA", ["Breast - Mammary Tissue"], "high", "All subtypes pooled."),
    "Cervical & Endocervical Cancer": ("CESC", ["Cervix - Ectocervix", "Cervix - Endocervix"], "medium", "Very small GTEx cervix groups."),
    "Cholangiocarcinoma": ("CHOL", ["Liver"], "low", "GTEx has no bile duct; liver is a rough normal."),
    "Colon Adenocarcinoma": ("COAD", ["Colon - Transverse"], "high", "Transverse, not sigmoid (sigmoid samples are mostly muscle)."),
    "Diffuse Large B-Cell Lymphoma": ("DLBC", ["Whole Blood"], "low", "Rough normal."),
    "Esophageal Carcinoma": ("ESCA", ["Esophagus - Mucosa"], "medium", ""),
    "Glioblastoma Multiforme": ("GBM", ["Brain - Cortex"], "high", ""),
    "Head & Neck Squamous Cell Carcinoma": ("HNSC", ["Minor Salivary Gland"], "low", "GTEx has no oral or throat mucosa."),
    "Kidney Chromophobe": ("KICH", ["Kidney - Cortex"], "medium", ""),
    "Kidney Clear Cell Carcinoma": ("KIRC", ["Kidney - Cortex"], "high", ""),
    "Kidney Papillary Cell Carcinoma": ("KIRP", ["Kidney - Cortex"], "high", ""),
    "Liver Hepatocellular Carcinoma": ("LIHC", ["Liver"], "high", "Hepatocellular carcinoma (HCC)."),
    "Lung Adenocarcinoma": ("LUAD", ["Lung"], "high", ""),
    "Lung Squamous Cell Carcinoma": ("LUSC", ["Lung"], "high", ""),
    "Mesothelioma": ("MESO", [], "none", "GTEx has no pleura."),
    "Ovarian Serous Cystadenocarcinoma": ("OV", ["Ovary"], "medium", "Serous type only."),
    "Pancreatic Adenocarcinoma": ("PAAD", ["Pancreas"], "high", ""),
    "Pheochromocytoma & Paraganglioma": ("PCPG", ["Adrenal Gland"], "low", "Rough normal."),
    "Prostate Adenocarcinoma": ("PRAD", ["Prostate"], "high", ""),
    "Rectum Adenocarcinoma": ("READ", ["Colon - Transverse"], "medium", "GTEx has no rectum; colon is used."),
    "Sarcoma": ("SARC", [], "none", "Mixed tissue types; no single GTEx normal."),
    "Skin Cutaneous Melanoma": ("SKCM", ["Skin - Sun Exposed (Lower Leg)", "Skin - Not Sun Exposed (Suprapubic)"], "medium", "Melanocytes are a small part of skin."),
    "Stomach Adenocarcinoma": ("STAD", ["Stomach"], "high", ""),
    "Testicular Germ Cell Tumor": ("TGCT", ["Testis"], "medium", ""),
    "Thymoma": ("THYM", [], "none", "GTEx has no thymus."),
    "Thyroid Carcinoma": ("THCA", ["Thyroid"], "high", ""),
    "Uterine Carcinosarcoma": ("UCS", ["Uterus"], "medium", ""),
    "Uterine Corpus Endometrioid Carcinoma": ("UCEC", ["Uterus"], "high", ""),
    "Uveal Melanoma": ("UVM", [], "none", "Eye tumour; no GTEx normal."),
}


def _pan_row(gene, group, idx):
    code, gtex, conf, note = PAN_PAIRS[group]
    get = lambda src, g, cls: idx.get((gene, src, g, cls))
    t, tn = get("TCGA", group, "tumour"), get("TCGA", group, "matched_normal")
    normals = [r for r in (get("GTEx", g, "normal") for g in gtex) if r]
    nm = _wmean(normals)
    diff = None if (not t or nm is None) else t["median"] - nm
    call = None if diff is None else ("high" if diff >= FOLD_LOG2 else "low" if diff <= -FOLD_LOG2 else "similar")
    return {"code": code, "tcga_group": group, "tumour": t, "tcga_matched_normal": tn, "gtex_tissues": gtex,
            "gtex_normal": normals, "normal_median_log2": None if nm is None else round(nm, 3),
            "tumour_median_log2": None if not t else round(t["median"], 3),
            "difference_log2": None if diff is None else round(diff, 3), "call": call,
            "match_quality": conf, "match_note": note}


def _all_expression(s, genes=None):
    stmt = select(Expression)
    if genes is not None:
        stmt = stmt.where(Expression.gene_symbol.in_(list(genes)))
    idx = {}
    for e in s.scalars(stmt):
        idx[(e.gene_symbol.upper(), e.source, e.group_name, e.sample_class)] = {
            "source": e.source, "group": e.group_name, "class": e.sample_class, "n": e.n_samples,
            "median": e.median_log2, "q25": e.q25_log2, "q75": e.q75_log2}
    return idx


@app.get("/api/cancer-types", tags=["Database"])
def cancer_types():
    """Cancer types in the database, how many entries each has, and the TCGA / GTEx groups they were matched to."""
    with Session(get_engine()) as s:
        counts = dict(s.execute(select(Gene.cancer_type, func.count(Gene.id)).group_by(Gene.cancer_type)).all())
        maps = {}
        for m in s.scalars(select(CancerMap)):
            maps.setdefault(m.cancer_type, []).append(m)
    out = []
    for c in sorted(counts, key=str.lower):
        ms = maps.get(c, [])
        out.append({"cancer_type": c, "entries": counts[c],
                    "tcga_groups": [m.group_name for m in ms if m.source == "TCGA"],
                    "gtex_tissues": [m.group_name for m in ms if m.source == "GTEx"],
                    "match_quality": ms[0].confidence if ms else None})
    return out


@app.get("/api/expression/genes", tags=["Expression"])
def expression_genes():
    """Genes that have RNA-seq expression data."""
    with Session(get_engine()) as s:
        return sorted(set(s.scalars(select(Expression.gene_symbol).distinct())))


@app.get("/api/expression/gene/{symbol}", tags=["Expression"])
def expression_pan_cancer(symbol: str):
    """One gene across ALL 33 TCGA cancer types (including liver, LIHC): tumour vs matching GTEx normal tissue."""
    sym = symbol.upper()
    with Session(get_engine()) as s:
        idx = _all_expression(s, [sym])
        in_db = set()
        for m in s.scalars(select(CancerMap).where(CancerMap.source == "TCGA")):
            in_db.add(m.group_name)
    groups = sorted({k[2] for k in idx if k[1] == "TCGA" and k[3] == "tumour"})
    if not groups:
        raise HTTPException(404, f"No expression data for '{symbol}'")
    cancers = []
    for g in groups:
        if g in PAN_PAIRS:
            row = _pan_row(sym, g, idx)
            row["in_cell_fate_database"] = g in in_db
            cancers.append(row)
    cancers.sort(key=lambda r: (r["difference_log2"] is None, -(r["difference_log2"] or 0)))
    gtex = sorted(({"group": k[2], **v} for k, v in idx.items() if k[1] == "GTEx"), key=lambda r: r["group"])
    return {"gene_symbol": sym, "unit": "log2(norm_count + 1), RSEM, from UCSC Xena TCGA TARGET GTEx",
            "rule": RULE_TEXT, "cancers": cancers, "gtex_tissues": gtex}


@app.get("/api/expression/matrix", tags=["Expression"])
def expression_matrix(metric: str = Query("difference", pattern="^(difference|tumour|normal)$",
                                          description="difference = tumour minus GTEx normal (log2); tumour = tumour median; normal = paired GTEx normal median")):
    """All genes x all TCGA cancer types, for heatmaps and rankings."""
    with Session(get_engine()) as s:
        idx = _all_expression(s)
    genes = sorted({k[0] for k in idx})
    key = {"difference": "difference_log2", "tumour": "tumour_median_log2", "normal": "normal_median_log2"}[metric]
    values = {g: {} for g in genes}
    for g in genes:
        for grp, (code, *_rest) in PAN_PAIRS.items():
            if (g, "TCGA", grp, "tumour") in idx:
                values[g][code] = _pan_row(g, grp, idx)[key]
    cancers = [{"code": c, "name": grp, "match_quality": q}
               for grp, (c, _gt, q, _n) in sorted(PAN_PAIRS.items(), key=lambda kv: kv[1][0])]
    return {"metric": metric, "unit": "log2(norm_count + 1)", "rule": RULE_TEXT, "genes": genes,
            "cancers": cancers, "values": values}


# ---- Download designer ------------------------------------------------------------------------------
# Expression level -> Boolean. "normal" is left blank on purpose: it is neither clearly on nor off.
BOOLEAN_MAP = {"high": "1", "absent_or_low": "0", "low": "0"}
RNA_VALUES = ("exact", "difference", "rnaseq_category")
EXTRA_COLUMNS = ("cancer_type", "cell_fate", "evidence_status", "tissue_type", "evidence_type")


def _list(text, sep):
    return [x.strip() for x in text.split(sep) if x.strip()] if text else []


def _role(fc):
    """Simple gene role used for colours: oncogene, suppressor, dual, stem, other."""
    t = (fc or "").lower()
    onc, tsg = "oncogene" in t, "suppressor" in t
    if onc and tsg or "dual" in t and (onc or tsg):
        return "dual"
    if onc:
        return "oncogene"
    if tsg:
        return "suppressor"
    if "stem" in t:
        return "stem"
    return "other"


def _missing_note(values, cancers):
    what = {"exact": "no TCGA tumour data",
            "difference": "no matching normal tissue",
            "rnaseq_category": "no matching normal tissue"}[values]
    names = sorted(cancers)
    shown = ", ".join(names[:3]) + (f" and {len(names) - 3} more" if len(names) > 3 else "")
    return (f"RNA-seq values are blank for {len(names)} cancer type(s) with {what} ({shown}). "
            "Boolean and High/low labels are still given for them.")


def build_matrix(ids, cancers, fates, genes, values, label_parts, label_sep, extras, merge, drop_empty, notes=None):
    """Returns (header, rows). Each row is one cancer type + cell fate (or one label, if rows are merged)."""
    parts = _list(label_parts, ",")
    if not parts or any(p not in ("cancer", "fate") for p in parts):
        raise HTTPException(400, "label_parts must be 'cancer', 'fate' or 'cancer,fate'")
    if any(x not in EXTRA_COLUMNS for x in extras):
        raise HTTPException(400, "extras can only contain: " + ", ".join(EXTRA_COLUMNS))
    with Session(get_engine()) as s:
        rows = list(s.scalars(select(Gene)))
        if ids:
            try:
                wanted = {int(x) for x in ids.split(",") if x.strip()}
            except ValueError:
                raise HTTPException(400, "ids must be numbers separated by commas")
            keys = {(r.cancer_type, r.cell_fate_category) for r in rows if r.id in wanted}
            rows = [r for r in rows if (r.cancer_type, r.cell_fate_category) in keys]
        maps = idx = None
        if values in RNA_VALUES:
            maps, idx = _load_expression(s, {r.gene_symbol.upper() for r in rows})
    want_cancers, want_fates = {c.lower() for c in cancers}, {f.lower() for f in fates}
    want_genes = {g.upper() for g in genes}
    if want_cancers:
        rows = [r for r in rows if r.cancer_type.lower() in want_cancers]
    if want_fates:
        rows = [r for r in rows if (r.cell_fate_category or "").lower() in want_fates]
    if want_genes:
        rows = [r for r in rows if r.gene_symbol.upper() in want_genes]
    if not rows:
        raise HTTPException(404, "No entries match these choices.")

    table = {}  # (cancer, fate) -> {"vals": {gene: value}, "ev": set, "tissue": set}
    missing = set()
    for r in sorted(rows, key=lambda r: (r.cancer_type.lower(), r.cell_fate_category or "", r.gene_symbol, r.id)):
        t = table.setdefault((r.cancer_type, r.cell_fate_category or ""), {"vals": {}, "ev": set(), "tissue": set()})
        level = r.expression_level or ""
        if values in RNA_VALUES:
            sm = _summarise(maps, idx, r.gene_symbol, r.cancer_type)
            key = {"exact": "tumour_median_log2", "difference": "difference_log2", "rnaseq_category": "call"}[values]
            v = "" if not sm.get("mapped") or sm.get(key) is None else str(sm[key])
            if v == "":
                missing.add(r.cancer_type)
        else:
            v = BOOLEAN_MAP.get(level, "") if values == "boolean" else ("" if level == "normal" else level)
        if r.gene_symbol in t["vals"] and t["vals"][r.gene_symbol] != v:
            v = ""  # two entries disagree: leave blank rather than guess
        t["vals"][r.gene_symbol] = v
        t["ev"].add(r.evidence_type or r.evidence_status or "")
        t["tissue"].add(r.tissue_type or "")
    if notes is not None and missing:
        notes.append(_missing_note(values, missing))

    def label(cancer, fate):
        return label_sep.join({"cancer": cancer, "fate": fate}[p] for p in parts)

    units = []  # one per output row
    if merge:
        merged = {}
        for (cancer, fate), t in table.items():
            m = merged.setdefault(label(cancer, fate), {"vals": {}, "cancers": [], "fates": [], "ev": set(), "tissue": set()})
            for g, v in t["vals"].items():
                if g in m["vals"] and m["vals"][g] != v:
                    m["vals"][g] = ""
                else:
                    m["vals"].setdefault(g, v)
            m["cancers"].append(cancer); m["fates"].append(fate); m["ev"] |= t["ev"]; m["tissue"] |= t["tissue"]
        for lab, m in merged.items():
            units.append((lab, m["vals"], sorted(set(m["cancers"])), sorted(set(m["fates"])), m["ev"], m["tissue"]))
    else:
        for (cancer, fate), t in table.items():
            units.append((label(cancer, fate), t["vals"], [cancer], [fate], t["ev"], t["tissue"]))

    all_genes = sorted({g for u in units for g in u[1]})
    if drop_empty:
        all_genes = [g for g in all_genes if any(u[1].get(g, "") != "" for u in units)]
        units = [u for u in units if any(u[1].get(g, "") != "" for g in all_genes)]
    header = [""] + all_genes + list(extras)
    out = []
    for lab, vals, cancers_, fates_, ev, tissue in units:
        ex = {"cancer_type": "; ".join(cancers_), "cell_fate": "; ".join(fates_),
              "evidence_status": "; ".join(sorted(x for x in ev if x)), "evidence_type": "; ".join(sorted(x for x in ev if x)), "tissue_type": "; ".join(sorted(x for x in tissue if x))}
        out.append([lab] + [vals.get(g, "") for g in all_genes] + [ex[e] for e in extras])
    return header, out


LIST_LAYOUTS = ("matrix", "list", "unified")


def build_list(ids, cancers, fates, genes, values, unified, notes=None):
    """One row per database entry: (cancer type, cell fate, gene, ...). Easier to copy and paste than the matrix."""
    with Session(get_engine()) as s:
        rows = list(s.scalars(select(Gene)))
        if ids:
            try:
                wanted = {int(x) for x in ids.split(",") if x.strip()}
            except ValueError:
                raise HTTPException(400, "ids must be numbers separated by commas")
            rows = [r for r in rows if r.id in wanted]   # lists contain exactly the chosen entries
        maps, idx = _load_expression(s, {r.gene_symbol.upper() for r in rows})
    wc, wf, wg = {c.lower() for c in cancers}, {f.lower() for f in fates}, {g.upper() for g in genes}
    rows = [r for r in rows if (not wc or r.cancer_type.lower() in wc) and (not wf or (r.cell_fate_category or "").lower() in wf)
            and (not wg or r.gene_symbol.upper() in wg)]
    if not rows:
        raise HTTPException(404, "No entries match these choices.")
    rows.sort(key=lambda r: (r.cancer_type.lower(), r.cell_fate_category or "", r.gene_symbol, r.id))
    out, missing = [], set()
    for r in rows:
        sm = _summarise(maps, idx, r.gene_symbol, r.cancer_type)
        level = r.expression_level or ""
        g = lambda k: "" if not sm.get("mapped") or sm.get(k) is None else sm[k]
        base = [r.cancer_type, r.cell_fate_category or "", r.gene_symbol]
        if unified:
            if sm.get("difference_log2") is None:
                missing.add(r.cancer_type)
            out.append(base + [_role(r.functional_classification), r.regulatory_state or "", level, BOOLEAN_MAP.get(level, ""),
                               g("tumour_median_log2"), g("normal_median_log2"), g("difference_log2"), g("call") or "",
                               r.evidence_type or ""])
        else:
            if values in RNA_VALUES:
                key = {"exact": "tumour_median_log2", "difference": "difference_log2", "rnaseq_category": "call"}[values]
                v = g(key)
                if v == "":
                    missing.add(r.cancer_type)
            else:
                v = BOOLEAN_MAP.get(level, "") if values == "boolean" else ("" if level == "normal" else level)
            out.append(base + [v])
    if unified:
        header = ["cancer_type", "cell_fate", "gene", "gene_role", "regulatory_state", "literature_expression", "boolean",
                  "tumour_median_log2", "normal_median_log2", "log2_difference", "rnaseq_call", "evidence_type"]
    else:
        header = ["cancer_type", "cell_fate", "gene", values]
    if notes is not None and missing and (unified or values in RNA_VALUES):
        notes.append(_missing_note("difference" if unified else values, missing))
    return header, out


def _design_args(ids, cancers, fates, genes, values, label_parts, label_sep, extras, details, merge, drop_empty):
    ex = _list(extras, ",") if extras is not None else (["cancer_type", "cell_fate"] if details else [])
    return dict(ids=ids, cancers=_list(cancers, "|"), fates=_list(fates, "|"), genes=_list(genes, ","),
                values=values, label_parts=label_parts, label_sep=label_sep, extras=ex, merge=merge,
                drop_empty=bool(ids) if drop_empty is None else drop_empty)


DESIGN_DOC = dict(
    ids="Comma-separated entry ids (for example the search results). Leave out for the whole database.",
    cancers="Only these cancer types, separated by | (for example Breast cancer|Colorectal cancer).",
    fates="Only these cell fate categories, separated by | (for example apoptosis|proliferation).",
    genes="Only these genes, comma-separated (for example TP53,MYC).",
    values="boolean = 1/0; category = high/low labels (literature); exact = TCGA tumour median log2; "
           "difference = tumour minus GTEx normal (log2); rnaseq_category = high/low/similar from RNA-seq.",
    label_parts="What the first (label) column contains: cancer, fate, or cancer,fate.",
    extras="Extra columns at the end, comma-separated: cancer_type, cell_fate, evidence_type, tissue_type.",
    merge="Merge rows that end up with the same label (disagreeing values are left blank).",
    drop_empty="Leave out rows and gene columns that have no values (default: true for search results).",
)


def _build(layout, ids, cancers, fates, genes, values, label_parts, label_sep, extras, details, merge, drop_empty, notes):
    a = _design_args(ids, cancers, fates, genes, values, label_parts, label_sep, extras, details, merge, drop_empty)
    if layout == "matrix":
        return build_matrix(**a, notes=notes)
    return build_list(a["ids"], a["cancers"], a["fates"], a["genes"], values, layout == "unified", notes)


@app.get("/api/download", tags=["Download"])
def download(
    ids: Optional[str] = Query(None, description=DESIGN_DOC["ids"]),
    cancers: Optional[str] = Query(None, description=DESIGN_DOC["cancers"]),
    fates: Optional[str] = Query(None, description=DESIGN_DOC["fates"]),
    genes: Optional[str] = Query(None, description=DESIGN_DOC["genes"]),
    values: str = Query("boolean", pattern="^(boolean|category|exact|difference|rnaseq_category)$", description=DESIGN_DOC["values"]),
    label_parts: str = Query("cancer,fate", description=DESIGN_DOC["label_parts"]),
    label_sep: str = Query(" | ", max_length=5),
    extras: Optional[str] = Query(None, description=DESIGN_DOC["extras"]),
    details: bool = Query(False, description="Older shortcut for extras=cancer_type,cell_fate"),
    merge: bool = Query(False, description=DESIGN_DOC["merge"]),
    drop_empty: Optional[bool] = Query(None, description=DESIGN_DOC["drop_empty"]),
    fmt: str = Query("csv", pattern="^(csv|tsv)$"),
    layout: str = Query("matrix", pattern="^(matrix|list|unified)$",
                        description="matrix = one column per gene (reference layout); list = one row per gene entry; "
                                    "unified = list with Boolean, RNA-seq tumour/normal medians and log2 difference together."),
):
    """Cell-fate file as CSV or TSV. Default: matrix in the reference layout (first header cell blank, one column per gene).

    You can design it: pick what the label column contains (cancer type can be left out), add or remove extra columns,
    and filter by cancer type, cell fate or gene.
    """
    notes = []
    header, rows = _build(layout, ids, cancers, fates, genes, values, label_parts, label_sep, extras, details, merge,
                          drop_empty, notes)
    out = io.StringIO()
    w = csv.writer(out, delimiter="\t" if fmt == "tsv" else ",")
    w.writerow(header)
    w.writerows(rows)
    return Response(
        content=out.getvalue().encode("utf-8-sig"),  # BOM so Excel reads the text correctly
        media_type="text/tab-separated-values; charset=utf-8" if fmt == "tsv" else "text/csv; charset=utf-8",
        headers={"Content-Disposition": f'attachment; filename="cell_fate_{layout}_{values}.{fmt}"',
                 "X-Download-Warning": " ".join(notes)[:500].encode("ascii", "replace").decode()})


@app.get("/api/download/preview", tags=["Download"])
def download_preview(
    ids: Optional[str] = None, cancers: Optional[str] = None, fates: Optional[str] = None, genes: Optional[str] = None,
    values: str = Query("boolean", pattern="^(boolean|category|exact|difference|rnaseq_category)$"),
    label_parts: str = "cancer,fate", label_sep: str = Query(" | ", max_length=5), extras: Optional[str] = None,
    details: bool = False, merge: bool = False, drop_empty: Optional[bool] = None,
    max_rows: int = Query(8, ge=1, le=50), max_cols: int = Query(10, ge=1, le=40),
    layout: str = Query("matrix", pattern="^(matrix|list|unified)$"),
):
    """The first rows and columns of the file the same options would give, so a format can be checked before downloading."""
    notes = []
    header, rows = _build(layout, ids, cancers, fates, genes, values, label_parts, label_sep, extras, details, merge,
                          drop_empty, notes)
    if layout != "matrix":
        return {"header": header, "rows": rows[:max_rows], "total_rows": len(rows), "total_gene_columns": None,
                "shown_gene_columns": None, "warnings": notes}
    n_extra = len(_list(extras, ",")) if extras is not None else (2 if details else 0)
    gene_cols = len(header) - 1 - n_extra
    keep = list(range(0, 1 + min(gene_cols, max_cols))) + list(range(1 + gene_cols, len(header)))
    return {"header": [header[i] for i in keep], "rows": [[r[i] for i in keep] for r in rows[:max_rows]],
            "total_rows": len(rows), "total_gene_columns": gene_cols, "shown_gene_columns": min(gene_cols, max_cols),
            "warnings": notes}


# ---- TISON files (provisional layouts: the TISON input format has not been confirmed yet) ------------------
TISON_NOTE = ("PROVISIONAL layout. Values are at cancer-type level (median of TCGA tumours vs median of GTEx normal tissue), "
              "not per patient. Unit: log2(norm_count + 1).")


def _csv_response(header, rows, filename, notes=None, bom=True):
    out = io.StringIO()
    w = csv.writer(out)
    w.writerow(header)
    w.writerows(rows)
    headers = {"Content-Disposition": f'attachment; filename="{filename}"'}
    if notes:
        headers["X-Download-Warning"] = " | ".join(notes)[:900]
    return Response(content=out.getvalue().encode("utf-8-sig" if bom else "utf-8"), media_type="text/csv; charset=utf-8", headers=headers)


def _r(v):
    return "" if v is None else v


@app.get("/api/tison/deviation", tags=["TISON"])
def tison_deviation(cancer: Optional[str] = Query(None, description="TCGA code, e.g. LIHC. Leave out for all 33 types"),
                    gene: Optional[str] = Query(None, description="One gene symbol. Leave out for all genes"),
                    fmt: str = Query("csv", pattern="^(csv|json)$")):
    """Deviation-from-normal file: for every gene and TCGA cancer type, tumour median, normal median,
    log2 difference, high/low/similar call and how well the normal tissue matches."""
    with Session(get_engine()) as s:
        idx = _all_expression(s, [gene.upper()] if gene else None)
    genes = sorted({k[0] for k in idx})
    if not genes:
        raise HTTPException(404, "No expression data for this selection.")
    rows = []
    for g in genes:
        for grp, (code, *_r_) in sorted(PAN_PAIRS.items(), key=lambda kv: kv[1][0]):
            if cancer and code != cancer.upper():
                continue
            if (g, "TCGA", grp, "tumour") not in idx:
                continue
            d = _pan_row(g, grp, idx)
            nn = sum(r["n"] for r in d["gtex_normal"])
            rows.append({"gene": g, "cancer_code": code, "tcga_group": grp,
                         "normal_tissue": "; ".join(d["gtex_tissues"]),
                         "tumour_median_log2": d["tumour_median_log2"], "normal_median_log2": d["normal_median_log2"],
                         "difference_log2": d["difference_log2"], "call": d["call"] or "no_normal",
                         "match_quality": d["match_quality"], "n_tumour": d["tumour"]["n"] if d["tumour"] else None,
                         "n_normal": nn or None, "match_note": d["match_note"]})
    if not rows:
        raise HTTPException(404, "No rows for this selection.")
    if fmt == "json":
        return {"note": TISON_NOTE, "rule": RULE_TEXT, "rows": rows}
    cols = list(rows[0].keys())
    return _csv_response(cols, [[_r(r[c]) for c in cols] for r in rows], "deviation_from_normal.csv",
                         [TISON_NOTE, RULE_TEXT, "call = no_normal means no matching normal tissue, so no deviation is given."])


@app.get("/api/tison/cell-fate", tags=["TISON"])
def tison_cell_fate(cancer_type: Optional[str] = Query(None, description="One cancer type; leave out for all"),
                    fmt: str = Query("csv", pattern="^(csv|json)$")):
    """Structured cell-fate file: one line per entry with Boolean state, role, and the RNA-seq deviation from normal."""
    rows = _all_entries(cancer_type)
    if not rows:
        raise HTTPException(404, "No entries for this cancer type.")
    with Session(get_engine()) as s:
        maps, idx = _load_expression(s, {r.gene_symbol.upper() for r in rows})
    out, no_norm = [], set()
    for r in rows:
        sm = _summarise(maps, idx, r.gene_symbol, r.cancer_type)
        diff = sm.get("difference_log2") if sm.get("mapped") else None
        if diff is None:
            no_norm.add(r.cancer_type)
        out.append({"cancer_type": r.cancer_type, "cell_fate": r.cell_fate_category or "unassigned",
                    "gene": r.gene_symbol, "role": _role(r.functional_classification),
                    "regulatory_state": r.regulatory_state or "", "expression_level": r.expression_level or "",
                    "boolean": BOOLEAN_MAP.get(r.expression_level or "", ""),
                    "tumour_median_log2": sm.get("tumour_median_log2") if sm.get("mapped") else None,
                    "normal_median_log2": sm.get("normal_median_log2") if sm.get("mapped") else None,
                    "difference_log2": diff,
                    "rnaseq_call": (sm.get("call") if sm.get("mapped") else None) or "no_normal",
                    "match_quality": sm.get("confidence") if sm.get("mapped") else None,
                    "evidence_type": r.evidence_type or "", "entry_id": r.id})
    notes = [TISON_NOTE, "boolean: high = 1, absent_or_low / low = 0, normal = blank."]
    if no_norm:
        notes.append(f"RNA-seq values are blank for {len(no_norm)} cancer type(s) with no matching normal tissue.")
    if fmt == "json":
        return {"note": notes, "rows": out}
    cols = list(out[0].keys())
    return _csv_response(cols, [[_r(r[c]) for c in cols] for r in out], "tison_cell_fate.csv", notes)


@app.get("/api/tison/normal-state", tags=["TISON"])
def tison_normal_state(cancer_type: Optional[str] = Query(None, description="One cancer type; leave out for all"),
                       on_threshold: float = Query(6.0, ge=0, le=20, description="Normal median log2(norm_count+1) at or above this = 1 (on); below = 0 (off). Provisional"),
                       mode: str = Query("relative", pattern="^(absolute|relative)$",
                                         description="absolute = use on_threshold; relative = 1 if the gene is above its own median across all GTEx tissues"),
                       layout: str = Query("list", pattern="^(list|matrix)$"),
                       fmt: str = Query("csv", pattern="^(csv|json)$")):
    """Normal-state control file: the same gene combinations as the cell-fate file, but showing whether each gene is
    on (1) or off (0) in the matching NORMAL tissue (GTEx). The on/off threshold is provisional and adjustable."""
    rows = _all_entries(cancer_type)
    if not rows:
        raise HTTPException(404, "No entries for this cancer type.")
    with Session(get_engine()) as s:
        maps, idx = _load_expression(s, {r.gene_symbol.upper() for r in rows})
    out, no_norm, weak = [], set(), set()
    for r in rows:
        sm = _summarise(maps, idx, r.gene_symbol, r.cancer_type)
        nm = sm.get("normal_median_log2") if sm.get("mapped") else None
        ms = maps.get(r.cancer_type) or []
        tissues = "; ".join(m.group_name for m in ms if m.source == "GTEx")
        allt = sorted(v["median"] for k, v in idx.items() if k[0] == r.gene_symbol.upper() and k[1] == "GTEx" and v["median"] is not None)
        rank = None if nm is None or not allt else round(sum(x < nm for x in allt) / len(allt), 2)
        if nm is None:
            b = ""
        elif mode == "relative":
            b = "1" if rank is not None and rank >= 0.5 else "0"
        else:
            b = "1" if nm >= on_threshold else "0"
        if nm is None:
            no_norm.add(r.cancer_type)
        elif sm.get("confidence") == "low":
            weak.add(r.cancer_type)
        out.append({"cancer_type": r.cancer_type, "normal_tissue": tissues, "cell_fate": r.cell_fate_category or "unassigned",
                    "gene": r.gene_symbol, "role": _role(r.functional_classification),
                    "normal_median_log2": nm, "normal_rank_across_tissues": rank, "normal_boolean": b,
                    "match_quality": sm.get("confidence") if sm.get("mapped") else None, "entry_id": r.id})
    rule = (f"normal_boolean: 1 if the normal-tissue median is at least {on_threshold} (log2 units), else 0."
            if mode == "absolute" else "normal_boolean: 1 if the gene is above its own median across all GTEx tissues, else 0.")
    notes = [TISON_NOTE, rule + " This definition is provisional and still needs to be agreed.",
             "normal_rank_across_tissues: share of GTEx tissues where this gene is lower than in this tissue (0 to 1)."]
    if no_norm:
        notes.append(f"Blank (no matching normal tissue): {len(no_norm)} cancer type(s).")
    if weak:
        notes.append(f"Rough normal tissue used for {len(weak)} cancer type(s): " + ", ".join(sorted(weak)) + ".")
    if layout == "matrix":
        genes = sorted({o["gene"] for o in out})
        groups = {}
        for o in out:
            groups.setdefault((o["cancer_type"], o["cell_fate"]), {})[o["gene"]] = o["normal_boolean"]
        header = ["cancer_type", "cell_fate"] + genes
        table = [[c, f] + [g.get(x, "") for x in genes] for (c, f), g in groups.items()]
        if fmt == "json":
            return {"note": notes, "header": header, "rows": table}
        return _csv_response(header, table, "normal_state_matrix.csv", notes)
    if fmt == "json":
        return {"note": notes, "rows": out}
    cols = list(out[0].keys())
    return _csv_response(cols, [[_r(r[c]) for c in cols] for r in out], "normal_state.csv", notes)


def _camel(text):
    words = [w for w in "".join(ch if ch.isalnum() else " " for ch in (text or "unassigned")).split() if w]
    return "".join("EMT" if w.lower() == "emt" else w[:1].upper() + w[1:] for w in words)


def _class_cells(rows, maps, idx, state, on_threshold, mode, fate_names):
    """Fate x gene Boolean cells (tumour or normal state). Returns cells, conflicts, flipped."""
    cells, conflicts, flipped = {}, set(), []
    for r in rows:
        fate = _camel(r.cell_fate_category) if fate_names == "tison" else (r.cell_fate_category or "unassigned")
        outcome = (r.cell_fate_outcome or "").lower()
        if fate_names == "tison":
            if r.cell_fate_category == "other_cell_death":
                fate = ("Ferroptosis" if "ferroptosis" in outcome else "Necroptosis" if "necroptosis" in outcome else "OtherCellDeath")
            elif r.cell_fate_category == "cell_death":   # old label, kept so an older database still works
                fate = ("Ferroptosis" if "ferroptosis" in outcome else "Necroptosis" if "necroptosis" in outcome
                        else "Apoptosis" if "apoptosis" in outcome else "CellDeath")
            elif r.cell_fate_category == "senescence":
                fate = "GrowthArrest"
        if state == "tumour":
            v = BOOLEAN_MAP.get(r.expression_level or "", "")
        else:
            sm = _summarise(maps, idx, r.gene_symbol, r.cancer_type)
            nm = sm.get("normal_median_log2") if sm.get("mapped") else None
            if nm is None:
                v = ""
            elif mode == "relative":
                allt = sorted(x["median"] for k, x in idx.items() if k[0] == r.gene_symbol.upper() and k[1] == "GTEx" and x["median"] is not None)
                v = "1" if allt and sum(x < nm for x in allt) / len(allt) >= 0.5 else "0"
            else:
                v = "1" if nm >= on_threshold else "0"
        if fate_names == "tison" and state == "tumour" and v in ("0", "1") and ("evasion" in outcome or "bypass" in outcome):
            v = "0" if v == "1" else "1"   # the entry describes the fate being blocked; the row shows the pattern that would switch it on
            flipped.append(f"{r.gene_symbol} in {fate}")
        key = (fate, r.gene_symbol)
        if key in cells and cells[key] != v:
            conflicts.add(key)
            v = ""
        cells[key] = v
    for key in conflicts:
        cells[key] = ""
    return cells, conflicts, flipped


@app.get("/api/tison/classification", tags=["TISON"])
def tison_classification(cancer_type: str = Query(..., description="One cancer type (TISON files are per cancer type)"),
                         state: str = Query("tumour", pattern="^(tumour|normal)$",
                                            description="tumour = Boolean from the curated entries; normal = Boolean from GTEx normal tissue"),
                         on_threshold: float = Query(6.0, ge=0, le=20, description="Only for state=normal"),
                         mode: str = Query("relative", pattern="^(absolute|relative)$", description="Only for state=normal"),
                         fate_names: str = Query("tison", pattern="^(tison|original)$",
                                                 description="tison = CamelCase without spaces (as in the TISON sample); original = as in the database")):
    """Cell Fate Classification File in the same layout as the TISON sample: empty top-left cell, one column per gene,
    one row per cell fate (the fate name in the first column), 1 = on, 0 = off, blank = not specified."""
    rows = _all_entries(cancer_type)
    if not rows:
        raise HTTPException(404, "No entries for this cancer type.")
    with Session(get_engine()) as s:
        maps, idx = _load_expression(s, {r.gene_symbol.upper() for r in rows})
    cells, conflicts, flipped = _class_cells(rows, maps, idx, state, on_threshold, mode, fate_names)
    notes = []
    genes = sorted({g for _f, g in cells})
    fates = sorted({f for f, _g in cells})
    header = [""] + genes
    table = [[f] + [cells.get((f, g), "") for g in genes] for f in fates]
    if state == "normal" and all(v == "" for v in cells.values()):
        notes.append("No matching normal tissue for this cancer type, so every value is blank.")
    if conflicts:
        notes.append("Left blank because two entries disagreed: " + ", ".join(f"{g} in {f}" for f, g in sorted(conflicts)))
    if fate_names == "tison":
        notes.append("Fate names follow TISON: apoptosis -> Apoptosis (ferroptosis and necroptosis kept as their own rows), "
                     "senescence -> GrowthArrest.")
        if flipped:
            notes.append("Entries describing evasion/bypass of a fate (the fate is blocked in the tumour) are inverted so the row shows the "
                         "pattern that switches the fate ON: " + ", ".join(flipped))
    notes.append("PROVISIONAL. Layout copied from the TISON sample files. Cancer-type level, not per patient. "
                 "One row per fate: all genes of that fate in one combination; blank = not specified.")
    name = cancer_type.replace(" ", "_").replace("/", "-")
    return _csv_response(header, table, f"CellFateClassification_{name}_{state}.csv", notes, bom=False)


@app.get("/api/tison/logic", tags=["TISON"])
def tison_logic(cancer_type: Optional[str] = Query(None, description="One cancer type; leave out for all"),
                on_threshold: float = Query(6.0, ge=0, le=20, description="Normal-tissue on/off cut-off (log2 units)"),
                mode: str = Query("relative", pattern="^(absolute|relative)$"),
                fmt: str = Query("csv", pattern="^(csv|json)$")):
    """Boolean logic per cancer type and cell fate. For each fate: the combination of genes (AND / OR / NOT) that switches
    it on, built from the curated entries, and whether the matching NORMAL tissue already shows that pattern."""
    rows = _all_entries(cancer_type)
    if not rows:
        raise HTTPException(404, "No entries for this cancer type.")
    with Session(get_engine()) as s:
        maps, idx = _load_expression(s, {r.gene_symbol.upper() for r in rows})
    out = []
    for ct in sorted({r.cancer_type for r in rows}):
        sub = [r for r in rows if r.cancer_type == ct]
        rule_cells, _c1, _f1 = _class_cells(sub, maps, idx, "tumour", on_threshold, mode, "tison")
        norm_cells, _c2, _f2 = _class_cells(sub, maps, idx, "normal", on_threshold, mode, "tison")
        tissue = "; ".join(m.group_name for m in (maps.get(ct) or []) if m.source == "GTEx")
        quality = next((m.confidence for m in (maps.get(ct) or []) if m.source == "GTEx"), "")
        for fate in sorted({f for f, _g in rule_cells}):
            lits = [(g, v) for (f, g), v in sorted(rule_cells.items()) if f == fate and v in ("0", "1")]
            if not lits:
                continue
            fmt_lit = lambda g, v: g if v == "1" else f"NOT {g}"
            r_and = " AND ".join(fmt_lit(g, v) for g, v in lits)
            r_or = " OR ".join(fmt_lit(g, v) for g, v in lits)
            have = [(g, v, norm_cells.get((fate, g), "")) for g, v in lits]
            known = [x for x in have if x[2] in ("0", "1")]
            hit = [x for x in known if x[1] == x[2]]
            if not known:
                verdict = "no normal data"
            elif len(hit) == len(lits):
                verdict = "normal tissue matches the full rule"
            elif hit:
                verdict = "normal tissue matches part of the rule"
            else:
                verdict = "normal tissue does not match the rule"
            out.append({"cancer_type": ct, "cell_fate": fate, "n_genes": len(lits), "rule_all_genes_AND": r_and,
                        "rule_any_gene_OR": r_or,
                        "normal_pattern": "; ".join(f"{g}={n}" for g, _v, n in have if n != ""),
                        "genes_matching_in_normal": f"{len(hit)} of {len(known)}" if known else "",
                        "verdict": verdict, "normal_tissue": tissue, "match_quality": quality})
    if not out:
        raise HTTPException(404, "No logic rules for this selection.")
    notes = ["PROVISIONAL. Cancer-type level, not per patient.",
             "rule: a gene alone means it must be ON; NOT gene means it must be OFF. AND = all genes together; OR = any one gene (both shown, because the curated entries do not say which applies).",
             "Evasion/bypass entries are inverted so the rule describes the pattern that switches the fate ON.",
             f"Normal tissue ON/OFF uses {'the fixed cut-off ' + str(on_threshold) if mode == 'absolute' else 'the gene-relative rule'} (provisional)."]
    if fmt == "json":
        return {"note": notes, "rows": out}
    cols = list(out[0].keys())
    return _csv_response(cols, [[_r(r[c]) for c in cols] for r in out], "boolean_logic.csv", notes)


def _parse_genes(text):
    seen, out = set(), []
    for g in re.split(r"[\s,;|]+", (text or "").upper()):
        g = g.strip()
        if g and g not in seen:
            seen.add(g); out.append(g)
    return out


@app.get("/api/cell-fate-file", tags=["Cell Fate Classification File"])
def cell_fate_file(genes: str = Query(..., description="Genes of your network, separated by commas, spaces or new lines"),
                   cancer_type: str = Query(..., description="One cancer type (see /api/cancer-types)"),
                   state: str = Query("tumour", pattern="^(tumour|normal)$"),
                   min_genes: int = Query(1, ge=1, le=20, description="A cell fate row is kept only if at least this many of your genes have an entry for it"),
                   fill_from_rnaseq: bool = Query(False, description="Also fill network genes that have no entry for a fate, from tumour-vs-normal RNA-seq (marked in the report)"),
                   on_threshold: float = Query(6.0, ge=0, le=20, description="Only for state=normal"),
                   mode: str = Query("relative", pattern="^(absolute|relative)$", description="Only for state=normal"),
                   fmt: str = Query("csv", pattern="^(csv|json)$")):
    """Cell Fate Classification File tuned to a network: the columns are exactly the genes you give (same order), and a
    cell fate row is kept only if enough of those genes are curated for it. A coverage report says what was left blank."""
    glist = _parse_genes(genes)
    if not glist:
        raise HTTPException(400, "Give at least one gene.")
    if len(glist) > 2000:
        raise HTTPException(400, "Please give at most 2000 genes.")
    rows_all = _all_entries(cancer_type)
    if not rows_all:
        raise HTTPException(404, "No entries for this cancer type.")
    gset = set(glist)
    rows = [r for r in rows_all if r.gene_symbol.upper() in gset]
    with Session(get_engine()) as s:
        maps, idx = _load_expression(s, gset | {r.gene_symbol.upper() for r in rows})
        in_db_elsewhere = {g for (g,) in s.execute(select(Gene.gene_symbol).distinct()) if g.upper() in gset}
    cells, conflicts, flipped = _class_cells(rows, maps, idx, state, on_threshold, mode, "tison") if rows else ({}, set(), [])
    # how many of the user's genes are curated for each fate
    per_fate = {}
    for (f, g), v in cells.items():
        per_fate.setdefault(f, set()).add(g)
    kept = sorted(f for f, gs in per_fate.items() if len(gs) >= min_genes)
    dropped = sorted(f for f in per_fate if f not in kept)
    filled = []
    if fill_from_rnaseq:
        for f in kept:
            for g in glist:
                if cells.get((f, g), "") != "":
                    continue
                sm = _summarise(maps, idx, g, cancer_type)
                if not sm.get("mapped"):
                    continue
                if state == "tumour":
                    v = {"high": "1", "low": "0"}.get(sm.get("call") or "", "")
                else:
                    nm = sm.get("normal_median_log2")
                    v = "" if nm is None else ("1" if nm >= on_threshold else "0")
                if v != "":
                    cells[(f, g)] = v; filled.append(f"{g} in {f}")
    header = [""] + glist
    table = [[f] + [cells.get((f, g), "") for g in glist] for f in kept]
    curated_here = sorted({r.gene_symbol.upper() for r in rows})
    other_cancers = sorted((in_db_elsewhere_upper := {g.upper() for g in in_db_elsewhere}) - set(curated_here))
    have_rna = sorted(g for g in glist if g not in set(curated_here) and g not in set(other_cancers) and any(k[0] == g for k in idx))
    unknown = [g for g in glist if g not in set(curated_here) and g not in set(other_cancers) and g not in set(have_rna)]
    coverage = {"cancer_type": cancer_type, "state": state, "genes_given": len(glist),
                "curated_in_this_cancer_type": curated_here,
                "in_database_but_other_cancer_types": other_cancers,
                "rnaseq_only": have_rna, "not_in_database": unknown,
                "fates_kept": kept, "fates_dropped_too_few_genes": dropped,
                "min_genes": min_genes, "filled_from_rnaseq": filled,
                "share_of_genes_with_a_curated_entry": round(len(curated_here) / len(glist), 2)}
    notes = ["PROVISIONAL. Cancer-type level, not per patient. Columns are your genes in your order; blank = not specified.",
             f"{len(curated_here)} of {len(glist)} genes have a curated entry in {cancer_type}."]
    if not kept:
        notes.append("No cell fate row reached the minimum number of genes, so the file has no rows. Try a lower minimum or another cancer type.")
    if flipped and state == "tumour":
        notes.append("Entries describing evasion/bypass of a fate are inverted so the row shows the pattern that switches the fate ON: " + ", ".join(flipped))
    if filled:
        notes.append("Values filled from RNA-seq (not from curated entries): " + ", ".join(filled))
    if fmt == "json":
        return {"note": notes, "coverage": coverage, "header": header, "rows": table}
    name = cancer_type.replace(" ", "_").replace("/", "-")
    return _csv_response(header, table, f"CellFateClassification_{name}_{state}_network.csv", notes, bom=False)


def _fate_label(r):
    fate = _camel(r.cell_fate_category)
    outcome = (r.cell_fate_outcome or "").lower()
    if r.cell_fate_category in ("other_cell_death", "cell_death"):
        fate = ("Ferroptosis" if "ferroptosis" in outcome else "Necroptosis" if "necroptosis" in outcome
                else "Apoptosis" if ("apoptosis" in outcome or r.cell_fate_category == "cell_death") else "OtherCellDeath")
    elif r.cell_fate_category == "senescence":
        fate = "GrowthArrest"
    return fate


@app.get("/api/gene-fate-summary", tags=["Cell Fate Classification File"])
def gene_fate_summary(genes: str = Query(..., description="Genes of your network, separated by commas, spaces or new lines"),
                      cancer_type: Optional[str] = Query(None, description="Leave out to search all cancer types"),
                      fmt: str = Query("csv", pattern="^(csv|json)$")):
    """Which cell fates each of your genes is linked to, in which cancer types (all curated entries for your genes)."""
    glist = _parse_genes(genes)
    if not glist:
        raise HTTPException(400, "Give at least one gene.")
    if len(glist) > 2000:
        raise HTTPException(400, "Please give at most 2000 genes.")
    gset = set(glist)
    rows = [r for r in _all_entries(cancer_type) if r.gene_symbol.upper() in gset]
    order = {g: i for i, g in enumerate(glist)}
    rows.sort(key=lambda r: (order.get(r.gene_symbol.upper(), 0), r.cancer_type or "", _fate_label(r)))
    header = ["gene", "cancer_type", "cell_fate", "role", "regulatory_state", "expression_level", "cell_fate_outcome"]
    table = [[r.gene_symbol, r.cancer_type, _fate_label(r), r.functional_classification or "", r.regulatory_state or "",
              r.expression_level or "", r.cell_fate_outcome or ""] for r in rows]
    found = sorted({r.gene_symbol.upper() for r in rows}, key=lambda g: order.get(g, 0))
    missing = [g for g in glist if g not in set(found)]
    fates = {}
    for r in rows:
        fates.setdefault(_fate_label(r), set()).add(r.gene_symbol.upper())
    coverage = {"genes_given": len(glist), "genes_found": len(found), "found": found, "not_in_database": missing,
                "genes_per_fate": {f: len(v) for f, v in sorted(fates.items())}}
    if fmt == "json":
        return {"coverage": coverage, "header": header, "rows": table}
    notes = [f"{len(found)} of {len(glist)} genes have at least one curated entry. Genes not found: " + (", ".join(missing[:200]) or "none")]
    return _csv_response(header, table, "GeneFateSummary.csv", notes)


@app.get("/api/genes/{gene_id}/logic", tags=["Database"])
def gene_logic(gene_id: int):
    """Boolean rule for the cell fate of this entry (same cancer type), and whether the normal tissue matches it."""
    with Session(get_engine()) as s:
        g = s.get(Gene, gene_id)
    if not g:
        raise HTTPException(404, "Entry not found.")
    try:
        res = tison_logic(cancer_type=g.cancer_type, on_threshold=6.0, mode="relative", fmt="json")
    except HTTPException:
        return {"rule": None}
    fate = _fate_label(g)
    row = next((r for r in res["rows"] if r["cancer_type"] == g.cancer_type and r["cell_fate"] == fate), None)
    return {"rule": row, "note": res["note"]}


@app.get("/api/tison/classification-package", tags=["TISON compatibility"])
def tison_package(cancer_type: str = Query(..., description="One cancer type"),
                  mode: str = Query("relative", pattern="^(absolute|relative)$"),
                  on_threshold: float = Query(6.0, ge=0, le=20)):
    """One zip for a cancer type: the classification file (cancer state) and its normal-state counterpart in the TISON layout,
    plus a companion sheet with the Boolean rule behind every fate row and whether the normal tissue matches it."""
    import zipfile
    name = re.sub(r"[^A-Za-z0-9]+", "", cancer_type) or "cancer"
    cancer = tison_classification(cancer_type=cancer_type, state="tumour", on_threshold=on_threshold, mode=mode, fate_names="tison")
    normal = tison_classification(cancer_type=cancer_type, state="normal", on_threshold=on_threshold, mode=mode, fate_names="tison")
    rules = tison_logic(cancer_type=cancer_type, on_threshold=on_threshold, mode=mode, fmt="csv")
    readme = (
        "Cell Fate Database - classification package for " + cancer_type + "\n\n"
        "1. CellFateClassification_" + name + "_cancer.csv  - upload this in TISON (Network Analysis > Cell Fate Classification).\n"
        "   Rows = cell fates, columns = genes, 1 = on, 0 = off, blank = not specified. Taken from the curated literature entries.\n"
        "2. CellFateClassification_" + name + "_normal.csv  - the same layout for the matching normal tissue (control). Provisional on/off cut-off: mode=" + mode + ".\n"
        "3. BooleanRules_" + name + ".csv  - for every fate: the AND / OR / NOT rule behind the row, and whether normal tissue matches it. For reading, not for upload.\n\n"
        "Rows for evasion or bypass of a fate are inverted so that the row shows the pattern that switches the fate on.\n"
        "Only genes with a curated entry for this cancer type are included. The on/off cut-off for normal tissue is provisional.\n"
    )
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr(f"CellFateClassification_{name}_cancer.csv", cancer.body)
        z.writestr(f"CellFateClassification_{name}_normal.csv", normal.body)
        z.writestr(f"BooleanRules_{name}.csv", rules.body)
        z.writestr("README.txt", readme)
    return Response(content=buf.getvalue(), media_type="application/zip",
                    headers={"Content-Disposition": f'attachment; filename="CellFatePackage_{name}.zip"'})


# ---- Fate wiring: combinations, crosstalk, similarity ---------------------------------------------------
def _all_entries(cancer_type=None):
    with Session(get_engine()) as s:
        stmt = select(Gene)
        if cancer_type:
            stmt = stmt.where(Gene.cancer_type == cancer_type)
        return list(s.scalars(stmt.order_by(Gene.cancer_type, Gene.cell_fate_category, Gene.gene_symbol, Gene.id)))


@app.get("/api/fate-combinations", tags=["Fate wiring"])
def fate_combinations(cancer_type: Optional[str] = Query(None, description="One cancer type; leave out for all"),
                      fmt: str = Query("json", pattern="^(json|csv)$")):
    """For each cancer type and cell fate: the genes (the gene combination) associated with it, with their role and state."""
    rows = _all_entries(cancer_type)
    if not rows:
        raise HTTPException(404, "No entries for this cancer type.")
    tree = {}
    for r in rows:
        tree.setdefault(r.cancer_type, {}).setdefault(r.cell_fate_category or "unassigned", []).append({
            "id": r.id, "gene": r.gene_symbol, "role": _role(r.functional_classification),
            "regulatory_state": r.regulatory_state, "expression_level": r.expression_level, "outcome": r.cell_fate_outcome})
    if fmt == "json":
        return {"cancers": [{"cancer_type": c, "fates": [{"cell_fate": f, "genes": g} for f, g in fs.items()]}
                            for c, fs in tree.items()]}
    out = io.StringIO()
    w = csv.writer(out)
    w.writerow(["cancer_type", "cell_fate", "n_genes", "gene_combination", "gene_details"])
    for c, fs in tree.items():
        for f, gl in fs.items():
            w.writerow([c, f, len(gl), " + ".join(g["gene"] for g in gl),
                        "; ".join(f"{g['gene']} ({g['role']}, {g['regulatory_state'] or '?'}, {g['expression_level'] or '?'})" for g in gl)])
    name = (cancer_type or "all_cancers").replace(" ", "_").replace("/", "-")
    return Response(content=out.getvalue().encode("utf-8-sig"), media_type="text/csv; charset=utf-8",
                    headers={"Content-Disposition": f'attachment; filename="fate_combinations_{name}.csv"'})


@app.get("/api/crosstalk", tags=["Fate wiring"])
def crosstalk(cancer_type: Optional[str] = Query(None, description="One cancer type; leave out for the whole database")):
    """Genes that appear in more than one cell-fate category, and how many genes each pair of fates shares."""
    rows = _all_entries(cancer_type)
    by_gene = {}
    for r in rows:
        d = by_gene.setdefault(r.gene_symbol, {"fates": set(), "cancers": set(), "role": _role(r.functional_classification)})
        d["fates"].add(r.cell_fate_category or "unassigned"); d["cancers"].add(r.cancer_type)
    shared = {g: d for g, d in by_gene.items() if len(d["fates"]) > 1}
    pairs = {}
    for g, d in shared.items():
        fl = sorted(d["fates"])
        for i in range(len(fl)):
            for j in range(i + 1, len(fl)):
                pairs.setdefault((fl[i], fl[j]), []).append(g)
    return {"cancer_type": cancer_type, "n_entries": len(rows),
            "genes": sorted(({"gene": g, "role": d["role"], "fates": sorted(d["fates"]), "cancers": sorted(d["cancers"])}
                             for g, d in shared.items()), key=lambda x: (-len(x["fates"]), x["gene"])),
            "pairs": sorted(({"fate_a": a, "fate_b": b, "genes": sorted(g), "n": len(g)} for (a, b), g in pairs.items()),
                            key=lambda x: (-x["n"], x["fate_a"], x["fate_b"]))}


@app.get("/api/similarity", tags=["Fate wiring"])
def similarity(min_entries: int = Query(2, ge=1, le=20, description="Only compare cancer types with at least this many entries"),
               limit: int = Query(200, ge=1, le=2000)):
    """Which cancer types have the most alike fate wiring: Jaccard overlap of their gene sets (and shared cell fates)."""
    genes, pairs_of = {}, {}
    for r in _all_entries():
        genes.setdefault(r.cancer_type, set()).add(r.gene_symbol)
        pairs_of.setdefault(r.cancer_type, set()).add((r.gene_symbol, r.cell_fate_category or "unassigned"))
    names = sorted(c for c, v in pairs_of.items() if len(v) >= min_entries)
    pairs = []
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            inter = genes[a] & genes[b]
            if inter:
                same = sorted(f"{g} | {f}" for g, f in pairs_of[a] & pairs_of[b])
                pairs.append({"a": a, "b": b, "jaccard": round(len(inter) / len(genes[a] | genes[b]), 3),
                              "n_shared": len(inter), "shared_genes": sorted(inter), "same_gene_and_fate": same})
    pairs.sort(key=lambda x: (-x["jaccard"], -x["n_shared"], x["a"], x["b"]))
    return {"unit": "Jaccard overlap of the cancer types' gene sets; 1 = identical genes, 0 = none shared",
            "cancers": [{"cancer_type": c, "n_entries": len(pairs_of[c]), "n_genes": len(genes[c])} for c in names],
            "pairs": pairs[:limit]}


@app.get("/api/genes/{gene_id}", tags=["Database"])
def get_gene(gene_id: int):
    with Session(get_engine()) as s:
        row = s.get(Gene, gene_id)
        if not row:
            raise HTTPException(404, "Gene entry not found")
        return row.to_dict()


# Local convenience only: when running on your own computer, also show the website.
# (On Vercel the "public" folder is served by Vercel itself.)
if not os.getenv("VERCEL"):
    from fastapi.staticfiles import StaticFiles
    _public = Path(__file__).resolve().parent / "public"
    if _public.exists():
        app.mount("/", StaticFiles(directory=_public, html=True), name="site")
