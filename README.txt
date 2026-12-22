# BIAM

BIAM is an educational web application for exploring DNA sequences. It combines a Python Flask backend with a responsive web interface and reports candidate genetic features on both DNA strands.

## Features

- Cleans input sequences by retaining the DNA bases `A`, `T`, `C`, and `G`.
- Reports sequence length, GC content, and the characters ignored during cleaning.
- Detects open reading frames (ORFs) across all six reading frames, with a configurable minimum amino acid length.
- Searches for bacterial promoter `-35` and `-10` box pairs, with configurable mismatch tolerance and spacing.
- Predicts rho-independent terminators using a simplified inverted-repeat and poly-T heuristic.
- Searches for Shine-Dalgarno motifs followed by an `ATG` start codon.
- Exports result tables as CSV and the cleaned sequence as FASTA.
- Provides an interface designed to work on desktop and mobile screens.

## Requirements

- Python 3.10 or later
- `pip`

## Run locally

Open a terminal in the project directory and run:

```powershell
py -m venv .venv
.\.venv\Scripts\Activate.ps1
py -m pip install -r requirements.txt
py app.py
```

Open [http://127.0.0.1:5000](http://127.0.0.1:5000) in a browser. Keep the terminal open while using the application. Press `Ctrl+C` in the terminal to stop the local server.

### macOS or Linux

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python app.py
```

## Deploy with GitHub and Render

GitHub stores and versions the source code. To publish the Flask application as a live website, connect the GitHub repository to a Python web host such as Render.

1. Push the project to a GitHub repository.
2. In Render, create a **Web Service** and connect the repository.
3. Set the build command to `pip install -r requirements.txt`.
4. Set the start command to `gunicorn app:app`.
5. Deploy and open the public URL provided by Render.

The repository should include `app.py`, `requirements.txt`, `templates/`, and `static/`. Do not commit passwords, API keys, or other secrets.

## Project structure

```text
.
├── app.py                  # Flask routes and DNA analysis
├── requirements.txt        # Python dependencies
├── templates/
│   └── index.html          # Web interface
└── static/
    ├── app.js              # Browser-side interactions
    └── style.css           # Interface styling
```

## Analysis notes

- ORFs start with `ATG` and end with `TAA`, `TAG`, or `TGA` in the same reading frame.
- Promoter candidates use approximate `TTGACA` and `TATAAT` motifs.
- Shine-Dalgarno candidates use an approximate `AGGAGG` motif followed by `ATG` within the configured search distance.
- Terminator detection uses a simplified hairpin and poly-T heuristic. It does not calculate RNA secondary-structure energy.
