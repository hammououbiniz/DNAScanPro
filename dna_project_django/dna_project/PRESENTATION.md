# 🎓 Présentation du Projet — ADN Analyzer

**Module :** Bio-Informatique & Intelligence Artificielle pour la Médecine  
**Niveau :** Master 1  
**Thème :** Analyse computationnelle de séquences ADN bactériennes

---

## 1. Contexte et Objectifs

Ce projet vise à développer une **application web complète** capable d'analyser une séquence ADN bactérienne et d'en extraire automatiquement les éléments fonctionnels clés :

- Les **phases ouvertes de lecture (ORF)** sur les deux brins
- L'**ORF codant potentiel** pour une protéine
- Les **signaux de régulation de la transcription** (promoteurs, terminateurs)
- Les **signaux de régulation de la traduction** (Shine-Dalgarno)

La séquence analysée (`~1800 nt`) est un fragment génomique bactérien fourni dans le cadre du cours.

---

## 2. Architecture Technique

```
Navigateur (HTML/CSS/JS)
        │  fetch POST /api/analyze/
        ▼
Django View (views.py)
        │
        ▼
Moteur d'analyse (analysis.py)
  ├── find_orfs()
  ├── find_motif()
  ├── find_terminators()
  └── find_shine_dalgarno()
        │
        ▼
JSON Response → Rendu dynamique dans le navigateur
```

L'architecture suit le pattern **MVC** propre à Django :
- **Model** : `AnalysisHistory` (historique des analyses en SQLite)
- **View** : `views.py` — logique métier et API REST
- **Template** : `index.html` — interface utilisateur

---

## 3. Résultats d'Analyse — Séquence Exemple

### 3.1 — Phases Ouvertes de Lecture (ORF)

La recherche est effectuée sur les **6 cadres de lecture** :

| Cadre | Brin | Description |
|---|---|---|
| +1 | 5'→3' | Commence au nucléotide 1 |
| +2 | 5'→3' | Commence au nucléotide 2 |
| +3 | 5'→3' | Commence au nucléotide 3 |
| −1 | 3'→5' | Brin complémentaire, cadre 1 |
| −2 | 3'→5' | Brin complémentaire, cadre 2 |
| −3 | 3'→5' | Brin complémentaire, cadre 3 |

**Algorithme :**
1. Parcourir la séquence codon par codon
2. Détecter `ATG` → ouverture d'un ORF
3. Détecter `TAA`, `TAG` ou `TGA` → fermeture de l'ORF
4. Conserver les ORFs ≥ 60 nt (≥ 20 acides aminés)

---

### 3.2 — ORF Potentiellement Codant

L'ORF **le plus long** est sélectionné comme candidat protéique. Ce critère biologique est justifié par :

- La **pression sélective** : les gènes fonctionnels codent généralement des protéines de taille significative
- La **traduction** : ATG en phase + codon stop = cadre de lecture cohérent
- La **masse moléculaire** estimée : `nb_aa × 110 Da`

La protéine est traduite grâce à la **table du code génétique universel** et les acides aminés sont colorés par propriété physicochimique :

| Couleur | Type | Acides Aminés |
|---|---|---|
| 🟢 Vert | Hydrophobes | A, V, L, I, P, F, W, M, G |
| 🔵 Bleu | Polaires | S, T, C, Y, N, Q |
| 🔴 Rouge | Chargés | D, E, K, R, H |
| 🟠 Orange | Stop | \* |

---

### 3.3 — Promoteurs Bactériens (σ70)

Les promoteurs bactériens reconnus par le facteur **σ70** de l'ARN polymérase sont caractérisés par deux éléments consensus :

```
5' ──── TTGACA ────(15-19 pb)──── TATAAT ──── +1 (TSS) ────── 3'
         Box -35                   Box -10
```

**Méthode de détection :**
- Distance de Hamming ≤ 2 mismatches par box
- Vérification de l'espacement : **15-19 pb** (optimal 16-18 pb)
- Recherche sur le brin sens 5'→3'

> Les promoteurs avec des mismatches restent fonctionnels mais avec une efficacité réduite (promoteurs faibles vs forts).

---

### 3.4 — Terminateurs Rho-Indépendants

Ces terminateurs intrinsèques sont formés par :

```
5' ── AAAGCCCGGG ──── CCCGGGCTT ──── TTTTTT ── 3'
      Tige 1 (5')    Tige 2 (3')    Queue polyT
          └─────── Boucle ────┘
```

**Méthode de détection :**
1. Recherche de **répétitions inversées** (tige 4-12 pb, boucle 3-8 nt)
2. Tolérance : ≤ 2 mésappariements dans la tige (G:U wobble inclus)
3. Queue **polyT ≥ 4 T** en aval de la structure
4. Score = `(2 × longueur_tige) − mismatches + nb_T`

La structure tige-boucle déstabilise la transcription en formant un **pseudonœud** sur l'ARN naissant, provoquant la dissociation de l'ARN polymérase.

---

### 3.5 — Sites Shine-Dalgarno (SD)

La séquence SD est complémentaire à l'extrémité 3' de l'**ARNr 16S** de la petite sous-unité ribosomique :

```
ARNr 16S (3'): ...AUUCCUCCACUAG-5'
                      ||||||||
Séquence SD (5'): ...AGGAGG...(7-9 nt)...ATG...
```

**Méthode de détection :**
- Consensus : `AGGAGG` (±1 mismatch)
- Distance au codon ATG : **7-9 nucléotides**
- Chaque SD est associé à son ATG aval

---

## 4. Interface Utilisateur

L'interface est conçue avec un **thème sombre scientifique** :
- Coloration des nucléotides (A=rouge, T=vert, G=bleu, C=jaune)
- Navigation par onglets (5 sections d'analyse)
- Tableau interactif des ORFs avec barres de score
- Mise en évidence visuelle des motifs

---

## 5. Technologies Utilisées

```
Backend  : Python 3.10 + Django 4.2
Database : SQLite (développement)
API      : REST — JSON via Fetch API
Frontend : HTML5 + CSS3 (Variables CSS, Grid, Flexbox)
           JavaScript Vanilla (ES6+)
Fonts    : Space Mono (monospace ADN) + Syne (titres)
```

---

## 6. Perspectives d'Amélioration

- **Intégration BLAST** : comparaison aux bases de données GenBank / UniProt
- **Prédiction de structure secondaire ARN** (Vienna RNAfold API)
- **Score CAI** (Codon Adaptation Index) pour mesurer l'efficacité de traduction
- **Visualisation circulaire** du génome (D3.js)
- **Export PDF** du rapport d'analyse
- **Support des formats FASTA / GenBank** en entrée
- **Déploiement** sur serveur (PostgreSQL + Gunicorn + Nginx)

---

## 7. Conclusion

Cette application démontre l'apport de la bio-informatique dans l'analyse génomique :
en quelques secondes, des algorithmes simples permettent d'extraire des informations
biologiques essentielles qui auraient nécessité des heures de travail manuel.

La combinaison **Django + Python** offre une architecture robuste, extensible et
facilement déployable pour ce type d'outil scientifique.

---

*Projet réalisé dans le cadre du Master Bio-Informatique & IA pour la Médecine.*
