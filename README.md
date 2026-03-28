# 🧬 ADN Analyzer — Application Django de Bio-Informatique

> Application web développée avec **Django** pour l'analyse de séquences ADN.  
> Projet pédagogique — Master 1 Bio-Informatique & Intelligence Artificielle pour la Médecine.

---

## 📋 Fonctionnalités

| Module | Description |
|---|---|
| **1 — ORF** | Détection des phases ouvertes de lecture sur les 6 cadres (3 sens + 3 antisens) |
| **2 — ORF Codant** | Sélection de l'ORF le plus long + traduction en protéine colorée par type d'acide aminé |
| **3.1 — Promoteur** | Localisation des Box -35 (TTGACA) et Box -10 (TATAAT) avec tolérance aux mismatches |
| **3.2 — Terminateur** | Détection des terminateurs Rho-indépendants (palindrome + polyT) |
| **3.3 — Shine-Dalgarno** | Recherche des sites SD (AGGAGG) en amont des codons ATG |

---

## 🗂️ Structure du Projet

```
dna_project/
│
├── dna_project/                  # Configuration Django
│   ├── __init__.py
│   ├── settings.py               # Paramètres du projet
│   ├── urls.py                   # URLs racines
│   └── wsgi.py                   # Point d'entrée WSGI
│
├── dna_analyzer/                 # Application principale
│   ├── __init__.py
│   ├── apps.py                   # Config de l'app
│   ├── admin.py                  # Interface admin
│   ├── models.py                 # Modèle AnalysisHistory
│   ├── views.py                  # Vues (index, API, historique)
│   ├── urls.py                   # URLs de l'app
│   ├── analysis.py               # 🔬 Logique bioinformatique Python
│   │
│   ├── templates/
│   │   └── dna_analyzer/
│   │       ├── index.html        # Interface principale
│   │       └── history.html      # Page historique
│   │
│   ├── static/
│   │   └── dna_analyzer/
│   │       ├── css/style.css     # Styles (thème sombre bio)
│   │       └── js/analyzer.js   # Logique frontend
│   │
│   └── migrations/
│       └── __init__.py
│
├── manage.py
├── requirements.txt
├── README.md
└── PRESENTATION.md
```

---

## ⚙️ Installation & Lancement

### 1. Cloner / télécharger le projet

```bash
cd dna_project/
```

### 2. Créer un environnement virtuel

```bash
python -m venv venv
source venv/bin/activate        # Linux / macOS
venv\Scripts\activate           # Windows
```

### 3. Installer les dépendances

```bash
pip install -r requirements.txt
```

### 4. Appliquer les migrations

```bash
python manage.py migrate
```

### 5. Créer un superutilisateur (optionnel — pour l'admin)

```bash
python manage.py createsuperuser
```

### 6. Lancer le serveur de développement

```bash
python manage.py runserver
```

### 7. Ouvrir dans le navigateur

```
http://127.0.0.1:8000/
```

---

## 🔬 API REST

L'application expose un endpoint JSON utilisé par le frontend.

### `POST /api/analyze/`

**Corps de la requête :**
```json
{
  "sequence": "ATGCATGCATGC..."
}
```

**Réponse :**
```json
{
  "sequence": "ATGCATGC...",
  "seq_length": 1800,
  "stats": {
    "gc_content": 34.2,
    "orf_count": 12,
    "longest_orf": 540,
    "promoter_count": 3,
    "sd_count": 7
  },
  "all_orfs": [...],
  "best_orf": {...},
  "promoters": [...],
  "terminators": [...],
  "sd_hits": [...]
}
```

---

## 🧪 Algorithmes implémentés

### Détection des ORFs
- Parcours des 6 cadres de lecture (3 sur brin sens, 3 sur brin antisens)
- ATG → codon stop (TAA, TAG, TGA)
- Longueur minimale : 60 nt (20 acides aminés)

### Recherche de promoteurs
- Distance de Hamming pour tolérer les mismatches (≤2 par box)
- Vérification de l'espacement Box-35 / Box-10 : 15-19 pb

### Terminateurs Rho-indépendants
- Recherche de répétitions inversées (tige 4-12 pb, boucle 3-8 nt)
- ≤2 mésappariements dans la tige
- Queue polyT ≥ 4 T en aval

### Shine-Dalgarno
- Consensus AGGAGG, tolérance ±1 mismatch
- Distance au codon ATG : 7-9 nucléotides

---

## 🛠️ Technologies

| Technologie | Rôle |
|---|---|
| **Python 3.10+** | Langage principal |
| **Django 4.2** | Framework web backend |
| **SQLite** | Base de données (historique) |
| **HTML5 / CSS3** | Interface utilisateur |
| **JavaScript (Vanilla)** | Frontend interactif |
| **Fetch API** | Communication AJAX avec le backend |

---

## 👨‍🎓 Auteur

Étudiant en **Master 1 Bio-Informatique & Intelligence Artificielle pour la Médecine**  
Analyse de séquences ADN — Génomique computationnelle

---

## 📄 Licence

Usage académique et pédagogique uniquement.
