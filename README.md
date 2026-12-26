<div align="center">

# 🧬 BIAM · Analyse de séquence ADN

**Application web pour l’identification des éléments génétiques bactériens dans une séquence ADN**

![Python](https://img.shields.io/badge/Python-3-blue?logo=python&logoColor=white)
![Flask](https://img.shields.io/badge/Flask-web-black?logo=flask)

</div>

---

## 📋 Sommaire

- [Aperçu](#-aperçu)
- [Fonctionnalités](#-fonctionnalités)
- [Installation](#-installation)
- [Utilisation](#-utilisation)
- [Méthode et paramètres](#-méthode-et-paramètres)
- [Structure du projet](#-structure-du-projet)
- [Limites](#-limites)

## 🔎 Aperçu

BIAM analyse une séquence ADN (collée ou importée au format FASTA / TXT) sur les deux brins et prédit les principaux signaux de l’expression génétique chez les bactéries.

## ✨ Fonctionnalités

| Module | Description |
|---|---|
| **ORF** | Recherche sur les six cadres de lecture |
| **Promoteurs** | Détection des boîtes -35 (`TTGACA`) et -10 (`TATAAT`) |
| **Shine-Dalgarno** | Détection du motif `AGGAGG` en amont d’un `ATG` |
| **Terminateurs** | Détection des terminateurs rho-indépendants (tige-boucle + poly-T) |
| **Traduction** | Protéine issue du plus long ORF |
| **Visualisation** | Carte des six cadres de lecture |
| **Export** | Résultats en CSV, séquence nettoyée en FASTA |

## ⚙️ Installation

```bash
git clone https://github.com/elmahdizar/ANALYSE_SEQUENCE_ADN.git
cd ANALYSE_SEQUENCE_ADN
pip install flask
```

## 🚀 Utilisation

```bash
python app.py
```

1. Ouvrir http://127.0.0.1:5000
2. Coller une séquence ou importer un fichier FASTA / TXT
3. Ajuster les paramètres si nécessaire
4. Cliquer sur **Analyser la séquence**

## 🧪 Méthode et paramètres

| Paramètre | Valeur par défaut |
|---|---|
| Longueur minimale d’un ORF | 30 aa |
| Différences tolérées par motif (-35, -10, SD) | 1 |
| Espacement -35 / -10 | 15 à 19 nt |
| Espacement SD / codon start | 4 à 13 nt |

- **Codon start :** `ATG`
- **Codons stop :** `TAA`, `TAG`, `TGA`
- **Terminateurs :** tige de 4 à 8 pb, boucle de 3 à 8 nt, au moins 4 T

## 📁 Structure du projet

```
ANALYSE_SEQUENCE_ADN/
├── app.py              # Serveur Flask et algorithmes d’analyse
├── templates/
│   └── index.html      # Interface utilisateur
├── static/             # Styles et scripts
└── README.md
```

## ⚠️ Limites

Les résultats sont des **prédictions à visée pédagogique**, à confirmer biologiquement. Les codons start alternatifs (`GTG`, `TTG`) ne sont pas pris en compte.
