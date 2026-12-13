# Hemoglobin protein database

A console application for searching and analysing 242 hemoglobin beta (HBB) proteins from different species.
The data is stored in PostgreSQL. The statistics and the sequence alignment algorithms
(Needleman-Wunsch, Smith-Waterman) are written by hand in Python, without numerical or bioinformatics libraries.

## Installation

Requirements: Python 3.12, PostgreSQL with a database `biodata`.

```powershell
cd BI-project
python -m venv .venv
.\.venv\Scripts\Activate.ps1
pip install -r requirements.txt

# create the table and load the data
psql -U postgres -h localhost -d biodata -f db/load_proteins.sql
```

The program connects to `host=localhost dbname=biodata user=postgres` by default.
Use the `BIODATA_DSN` environment variable for other settings.

## Usage

```powershell
python main.py search --taxon Primates
python main.py group "Плацентни бозайници"
python main.py stats
python main.py align P68871 P02070
python main.py query P02070
```

All commands and options: [HELP.md](HELP.md).

## Project structure

| File | Contents |
|---|---|
| `main.py` | Console commands and output formatting |
| `db.py` | Database connection |
| `analysis.py` | Statistics: grouping, frequencies, mean, median, standard deviation, text bars |
| `align.py` | Needleman-Wunsch, Smith-Waterman, traceback, match/mismatch scoring, input validation, list of substitutions |
| `db/load_proteins.sql` | Table definition and CSV import |
| `information/hemoglobin_proteins.csv` | Source data (UniProtKB/Swiss-Prot) |
| `output/` | Charts created by `stats` |

## Libraries

Only two: `psycopg` (PostgreSQL driver) and `matplotlib` (charts).
