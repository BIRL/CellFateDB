# Cancer Cell Fate Database

A website + API that serves 79 gene entries (molecular and functional classification, regulatory state,
expression level, cell fate outcome, pathway, evidence) from a MariaDB database.

```
Browser  ->  public/index.html (the web page)
              |  asks
              v
         api/index.py (FastAPI, read-only)  ->  MariaDB (your hosted database)
```

Everything is hosted on Vercel except the database, which lives in MariaDB Cloud.

## What is in this folder
| Path | What it is |
|---|---|
| `data/source/*.xlsx` | Your original Excel file |
| `data/genes_clean.csv` | Cleaned copy, ready to load into the database |
| `database/genes_mariadb.sql` | The same data as a SQL file (creates the table and all 79 rows) |
| `scripts/import_to_mariadb.py` | Loads the CSV into MariaDB (option B below) |
| `api/index.py` | The API |
| `public/index.html` | The website |
| `vercel.json`, `requirements.txt` | Settings Vercel needs |
| `.env.example` | Template for your private database details |

---
## Step 1. Put the data into MariaDB (choose ONE way)

### Option A: paste a SQL file (no programming)
1. In MariaDB Cloud open your service and look for **SQL Editor**, **Query** or **Connect > Web console**.
2. Run `CREATE DATABASE IF NOT EXISTS cellfate;` then `USE cellfate;`.
3. Open `database/genes_mariadb.sql` in any text editor, copy everything, paste it into the editor and run it.
4. Check: `SELECT COUNT(*) FROM genes;` should show **79**.

### Option B: run the import script from your computer
Windows (PowerShell), inside this folder:
```
python -m venv .venv
.venv\Scripts\activate
pip install -r requirements.txt
copy .env.example .env
```
Open `.env` in Notepad and fill in host, port, user, password and database name from MariaDB Cloud, then:
```
python scripts\import_to_mariadb.py
```
Type `yes`. It should end with `Rows now in database: 79`.
(Mac/Linux: use `source .venv/bin/activate` and `cp` instead of `copy`.)

## Step 2. Create a read-only user for the website (important)
The website should only be able to READ. Run this in the SQL editor (change the password):
```sql
CREATE USER 'web_reader'@'%' IDENTIFIED BY 'a-long-random-password';
GRANT SELECT ON cellfate.* TO 'web_reader'@'%';
```
If the MariaDB Cloud portal has its own "Users" screen, create a user there with **SELECT only** instead.
Use THIS user in Vercel. Keep the admin user for yourself.

## Step 3. (Optional) Test on your computer first
With `.env` filled in:
```
python -m uvicorn api.index:app --reload
```
Open http://localhost:8000 . You should see the table. http://localhost:8000/docs shows the API.

## Step 4. Upload to GitHub
1. On github.com click **New repository** (name: `gene-explorer`; Private is fine, Vercel can still use it).
2. Click **uploading an existing file** and drag in the CONTENTS of this folder.
   **Do not upload a `.env` file** (it holds your password).
3. Click **Commit changes**.

## Step 5. Deploy on Vercel
1. Go to vercel.com, sign in with GitHub, click **Add New > Project** and import `gene-explorer`.
2. Framework Preset: **Other**. Leave build settings empty.
3. Open **Environment Variables** and add (use the READ-ONLY user):
   `DB_HOST`, `DB_PORT` (3306), `DB_USER`, `DB_PASSWORD`, `DB_NAME` (cellfate)
4. Click **Deploy**.
5. Open `https://YOUR-PROJECT.vercel.app/api/health` . You should see `{"status":"ok","genes":79}`.
6. Open `https://YOUR-PROJECT.vercel.app/` for the website.

## API endpoints
| URL | Returns |
|---|---|
| `/api/health` | Status and number of entries |
| `/api/genes` | All entries. Optional: `?q=tp53`, `&functional_classification=Oncogene`, `&regulatory_state=...`, `&expression_level=...`, `&evidence_status=candidate` |
| `/api/genes/symbol/TP53` | All entries for one gene |
| `/api/genes/12` | One entry by id |
| `/api/filters` | Values available for the filters |

## Troubleshooting
- **First load is slow or says "waking up the database":** the serverless database sleeps when idle. The page retries automatically. Wait 10-20 seconds.
- **`/api/health` says the database is unavailable:** check, in order: (1) the five Environment Variables in Vercel have no typos or spaces; (2) the MariaDB IP allowlist is "Open to all 0.0.0.0/0"; (3) after changing variables, click **Redeploy** in Vercel.
- **SSL / certificate error in the Vercel logs:** add the variable `DB_SSL_VERIFY` = `false` (connection stays encrypted but the server certificate is not checked). If MariaDB gave you a certificate file, put it in the project as `certs/ca.pem` and set `DB_SSL_CA` = `certs/ca.pem` instead.
- **Page shows "Could not load the data":** open `/api/health` directly; the message there tells you whether it is the API or the database.

## Notes about the data (please review)
- 25 entries start with `CANDIDATE:` and 11 with `VALIDATED:`; the other 43 have no label. The site shows this as an **Evidence** badge. Please confirm "candidate" means what you want users to understand.
- The file is named "human", but some evidence notes mention mouse models. Consider a note on the site.
- Free-text columns (`cell_fate_outcome` has ~50 distinct phrasings) are searchable but not offered as a dropdown.
- Only changes made to your values: trimmed stray spaces, renamed the column `expression _ level` to `expression_level`, and made `differentiation block` match `differentiation_block`.
