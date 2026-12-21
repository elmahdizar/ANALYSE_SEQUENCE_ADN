# BIAM — Analyse ADN

## Installation et lancement (Windows)
Ouvrez PowerShell dans ce dossier, puis lancez :

```powershell
py -m venv .venv
.\.venv\Scripts\Activate.ps1
py -m pip install -r requirements.txt
py app.py
```

Ouvrez ensuite http://127.0.0.1:5000 dans votre navigateur. Pour arrêter le serveur, faites Ctrl+C dans PowerShell.

Cette version utilise Flask pour le backend et HTML/CSS pour l'interface. Elle propose les statistiques de séquence, ORF sur six cadres, promoteurs, terminateurs heuristiques, sites Shine-Dalgarno et exports CSV/FASTA. Les prédictions sont pédagogiques et doivent être confirmées biologiquement.
