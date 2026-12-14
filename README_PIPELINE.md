# Cell Fate Database: pipeline package

This folder explains how the Cell Fate Database was built, from literature to website, and holds the files that are
NOT already in the website repository (the website repository has `index.py`, `public/index.html`,
`requirements.txt`, `.env.example`, `.gitignore`).

Items marked **[TO CONFIRM]** are steps whose exact method the author must confirm before this is treated as final.

## 1. What the system is

```
Literature curation (Google Sheet / Excel)  ->  MariaDB table "genes"
UCSC Xena (TCGA + GTEx, bulk RNA-seq)       ->  MariaDB table "expression_summary"
Cancer-type matching (TCGA / GTEx)          ->  MariaDB table "cancer_type_map"
                          |
                          v
        index.py  (FastAPI, Python; reads the database, builds the files)
                          |
                          v
        public/index.html (website: Browse, Pan-cancer, Heatmap, Fate wiring, Download)
```
Purpose: give the TISON network tool a Cell Fate Classification file (rows = cell fates, columns = genes, 1/0),
built from curated gene-state-to-fate entries and tumour-vs-normal expression.

## 2. Current content (from `data/genes_clean_with_disease.csv`)
92 entries, 67 genes, 53 cancer types / disorders / models
(Cancer 77, Genetic disorder 9, Non-disease model 6). **[TO CONFIRM]** that this CSV matches the live database.

## 3. How it was built, in order

1. **Curate entries from the literature.** One row per finding: cancer type, tissue, gene, classifications,
   regulatory state, expression level, cell fate outcome, pathway, evidence (references). Kept in a Google Sheet / Excel file.
   Rule used for new entries: at least 3 references, at least 1 read beyond the abstract, evidence type recorded, conflicts noted.
2. **Clean and load the entries.** `scripts/prepare_data.py` (original version) turns the Excel file into `genes_clean.csv`
   and a SQL file. `scripts/import_to_mariadb.py` loads the CSV into MariaDB. Later columns (`evidence_type`,
   `evidence_omics`, `disease_category`) were added afterwards; the current table layout is the `Gene` class in `index.py`.
   **[TO CONFIRM]** how the latest 92 entries were loaded (SQL pasted in DBeaver, or the import script).
3. **Run the SQL updates** in `database/` (all start with `USE cellfate;`):
   `update_evidence_status.sql`, `add_disease_category.sql`, `rename_cell_death_to_apoptosis.sql`.
   **[TO CONFIRM]** that all three were run, and in this order.
4. **Expression data.** `scripts/fetch_expression.py` reads UCSC Xena "TCGA TARGET GTEx" (TCGA and GTEx processed
   together; values = log2(norm_count + 1), RSEM) and writes `expression_summary.csv`: per gene and group, number of samples,
   median, mean, 25th and 75th percentile. The website uses the **median**.
   The CSV is in `data/`. **[TO CONFIRM]** how it was loaded into the `expression_summary` table.
5. **Cancer-type matching.** Each cancer type in the database is matched to TCGA tumour group(s) and GTEx normal tissue(s),
   with a confidence level. Draft review sheet: `data/cancer_type_TCGA_GTEx_mapping_DRAFT.xlsx`. The result lives in the
   `cancer_type_map` table. **[TO CONFIRM]** the final matches and how they were loaded.
6. **Disease category and confidence.** `data/disease_category_confidence_DRAFT.xlsx` (draft: Cancer / Genetic disorder /
   Non-disease model, and a confidence score from the number of distinct references).
7. **Reference check.** `scripts/check_references.py` (run in Google Colab) checks that each PMID / PMC id / DOI exists and
   shows the real paper title, so a person can confirm the paper matches the claim. It cannot judge the science.
8. **API and website.** `index.py` and `public/index.html` (in the website repository).

## 4. Rules and definitions used by the API (provisional, to be approved)
- Tumour vs normal: difference = tumour median log2 minus GTEx normal median log2. high if >= 1, low if <= -1, else similar.
  When one cancer type maps to several groups, medians are combined as a sample-weighted average.
- Classification file: cancer state (1/0) from the curated entries; entries about evading or bypassing a fate are inverted so the
  row shows the pattern that switches the fate on. Normal state (1/0) from GTEx: default = above the gene's own median across
  normal tissues; a fixed log2 cut-off is also available. The cut-off is **provisional**.
- Boolean logic file: the genes per cancer and fate written with AND and with OR. Which combination is correct is **not decided**.
- Expression on the site is bulk RNA-seq (TCGA, GTEx). There is no single-cell data.
- SIGNOR (CC BY 4.0) was used separately, to build the 8-gene colorectal network rules for TISON.

## 5. Running it
- Settings come from environment variables, never from code: copy `.env.example` to `.env` and fill in `DB_HOST`, `DB_PORT`,
  `DB_USER`, `DB_PASSWORD`, `DB_NAME`. Do not commit `.env`.
- The website API should connect with a **read-only** database user. **[TO CONFIRM]** whether the live deployment does.
- Local run: `pip install -r requirements.txt`, then `uvicorn index:app`.

## 6. Notes for moving to a local server
Needs Python 3, the packages in `requirements.txt`, a MariaDB database with the three tables above (export from the current database
with a full dump, so structure and data both move), the environment variables, and a way to serve the `public` folder.

## 7. Files in this folder
| Path | What it is |
|---|---|
| `scripts/fetch_expression.py` | Builds the expression summary from UCSC Xena |
| `scripts/prepare_data.py` | Original Excel to CSV / SQL step (older 11-column layout) |
| `scripts/import_to_mariadb.py` | Original CSV to MariaDB loader (may need updating for newer columns) |
| `scripts/check_references.py` | Reference identifier check (Colab) |
| `database/*.sql` | One-off update scripts, run in DBeaver |
| `data/genes_clean_with_disease.csv` | The curated entries (current export) |
| `data/expression_summary.csv` | TCGA / GTEx summaries per gene and group |
| `data/*_DRAFT.xlsx` | Cancer-type matching and disease-category review sheets |
