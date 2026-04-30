# 🧬 Protein Disorder-to-Function Linker

![Python](https://img.shields.io/badge/Python-3.8%2B-blue?logo=python&logoColor=white)
![Streamlit](https://img.shields.io/badge/Streamlit-app-FF4B4B?logo=streamlit&logoColor=white)
![License](https://img.shields.io/badge/License-MIT-green)
![Course](https://img.shields.io/badge/CMPS%20297AF-Path%20A-purple)

A modular Python bioinformatics pipeline that integrates **per-residue intrinsic disorder predictions** with **functional annotations from UniProt** — including domains, binding sites, PTM motifs, and disease-associated variants. Results are scored, visualized, and accessible via both a CLI and an interactive **Streamlit** web app.

---

## 🧫 Biological Motivation

Many proteins contain regions that lack a fixed 3D structure — **Intrinsically Disordered Regions (IDRs)**. Far from being non-functional "junk," IDRs are enriched at:

- Protein–protein interaction interfaces
- Post-translational modification (PTM) sites
- Disease-related mutation hotspots

This tool systematically identifies **where disorder and function intersect**, quantifying the relationship through a per-feature **Disorder-Function Linkage Score (DFLS)**.

---

## 📁 Project Structure

```
protein_disorder_linker/
├── app.py            – Streamlit web interface
├── main.py           – CLI entry point; orchestrates the pipeline
├── uniprot_api.py    – Fetches sequence, domains, motifs, binding sites, variants
├── disorder_api.py   – IUPred3 per-residue disorder predictions
├── integrator.py     – Maps IDRs to functional annotations
├── scorer.py         – Computes Disorder-Function Linkage Score (DFLS)
├── visualizer.py     – Disorder profile + annotated linear protein map
├── requirements.txt
├── data/             – (Optional) cached API responses
└── outputs/          – Generated plots and JSON results
```

---

## ⚙️ Installation

```bash
git clone https://github.com/your-username/protein-disorder-linker.git
cd protein-disorder-linker
pip install -r requirements.txt
```

---

## 🚀 Usage

### Streamlit Web App (recommended)

```bash
streamlit run app.py
```

Enter any UniProt accession ID (e.g., `P04637` for TP53) and click **Run Analysis** to get an interactive view of disorder profiles, functional maps, and scored annotations.

### CLI

```bash
# Run on TP53 (canonical human tumor suppressor)
python main.py --uniprot P04637

# Custom disorder threshold + save JSON output
python main.py --uniprot P04637 --disorder-threshold 0.6 --save-json

# Save plots to a specific directory
python main.py --uniprot P04637 --output results/TP53/

# Skip visualization (useful for batch runs)
python main.py --uniprot P04637 --no-plot
```

---

## 🔬 Pipeline Overview

```
UniProt Accession
      │
      ▼
[1] uniprot_api.py   → sequence, domains, motifs, binding sites, variants
      │
      ▼
[2] disorder_api.py  → per-residue IUPred3 disorder scores
      │
      ▼
[3] integrator.py    → IDR intervals + overlap with functional features
      │
      ▼
[4] scorer.py        → DFLS scores for sites, domains, variants
      │
      ▼
[5] visualizer.py    → disorder_profile.png + annotated_map.png
```

---

## 📊 Output

| File | Description |
|------|-------------|
| `{ACC}_disorder_profile.png` | Per-residue IUPred3 score with IDR shading and site markers |
| `{ACC}_annotated_map.png`    | 4-track linear map: IDRs, domains, sites, variants |
| `{ACC}_results.json`         | Full scored results (with `--save-json`) |

---

## 🏅 Scoring: Disorder-Function Linkage Score (DFLS)

| Component | Weight | Description |
|-----------|--------|-------------|
| Local disorder score | 40% | IUPred3 score at the exact site residue |
| IDR mean score | 25% | Average disorder of the surrounding region |
| Overlap fraction | 20% | Fraction of the feature within the IDR |
| Disease association | 15% | Boost for variants linked to disease |

Scores are classified as **high** (≥ 0.75), **medium** (≥ 0.50), or **low**.

---

## 🧪 Example Proteins to Try

| UniProt ID | Protein | Why interesting |
|------------|---------|-----------------|
| `P04637` | TP53 (human) | Disordered N/C termini, many disease variants |
| `P42858` | Huntingtin | Polyglutamine disorder, neurodegeneration |
| `P10636` | Tau | Fully disordered IDP, Alzheimer's disease |
| `Q9NR61` | DYRK1A | Kinase with IDR-mediated substrate recognition |

---

## 📚 References

- [IUPred3](https://iupred3.elte.hu/) — Intrinsic disorder prediction
- [UniProt REST API](https://www.uniprot.org/help/api) — Protein functional annotations
- [Streamlit](https://streamlit.io/) — Interactive web app framework
