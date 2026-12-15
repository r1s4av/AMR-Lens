# AMR-Lens
### Rule-Based and Machine Learning Approaches for Antimicrobial Resistance Prediction

## Project Overview

AMR-Lens is a research-oriented project focused on antimicrobial resistance (AMR) prediction using rule-based approaches and machine learning techniques.

The project investigates and compares the performance of rule-based prediction methods with Random Forest (RF) models for predicting antibiotic resistance. It evaluates prediction performance under different experimental settings, including random evaluation and generalisation to unseen studies.

The aim is to examine how different prediction approaches perform on antimicrobial resistance datasets and assess their ability to generalise across study populations.

## Objectives

- Analyse antimicrobial resistance data.
- Implement rule-based prediction approaches.
- Apply machine learning techniques using Random Forest.
- Compare prediction performance across different evaluation settings.
- Evaluate model generalisation on unseen studies.
- Examine the effectiveness of rule-based and machine learning approaches for antibiotic resistance prediction.

## Technologies Used

- **Python** – Core programming language.
- **Pandas** – Data manipulation and analysis.
- **NumPy** – Numerical computing.
- **Scikit-learn** – Machine learning implementation and evaluation.
- **Matplotlib** – Data visualization.
- **SciPy** – Scientific computing.
- **Git & GitHub** – Version control and project hosting.
- **Git LFS** – Management of large dataset files.

## Project Structure

```text
AMR-Lens/
│
├── Input/
│   ├── amr_records(ciprofloxacin).csv
│   ├── amr_records(gentamicin).csv
│   ├── amr_records(tetracycline).csv
│   └── amr_records_geno.csv
│
├── outputs/
│   ├── fig_genes.png
│   ├── fig_results.png
│   ├── report_tables.md
│   ├── results_ciprofloxacin.csv
│   ├── results_gentamicin.csv
│   ├── results_tetracycline.csv
│   └── other analysis outputs
│
├── AMR_Lens_cipro_check.py
├── AMR_Lens_cipro_refine.py
├── AMR_Lens_clean.py
├── AMR_Lens_extras.py
│
├── .gitattributes
├── .gitignore
├── requirements.txt
├── README.md
└── LICENSE
```

## Datasets

The project uses four input CSV datasets:

1. **Ciprofloxacin dataset** – Antimicrobial resistance records for ciprofloxacin.
2. **Gentamicin dataset** – Antimicrobial resistance records for gentamicin.
3. **Tetracycline dataset** – Antimicrobial resistance records for tetracycline.
4. **Genotype dataset** – Genotypic records used in the analysis.

The datasets are included in the `Input/` directory.

The large genotype dataset (`amr_records_geno.csv`) is managed using Git Large File Storage (Git LFS) because it exceeds GitHub's standard 100 MB file limit.

## Results

### Gentamicin

The following performance values were obtained under the respective evaluation settings:

| Method | Performance (%) |
|---|---:|
| Rule – Random | 96.3 |
| Rule – Unseen Studies | 96.6 |
| Random Forest – All Genes, Unseen Studies | 84.3 |

These results illustrate the performance of rule-based and machine learning approaches under different evaluation settings.

## Installation and Setup

### 1. Clone the Repository

```bash
git clone https://github.com/r1s4av/AMR-Lens.git
cd AMR-Lens
```

### 2. Install Git LFS

Git LFS is required to retrieve the large genotype dataset.

Install Git LFS from:

https://git-lfs.com/

Initialize it:

```bash
git lfs install
```

Download the LFS-managed files:

```bash
git lfs pull
```

### 3. Install Python Dependencies

It is recommended to use a virtual environment.

```bash
python -m venv .venv
```

Activate it on Windows:

```powershell
.venv\Scripts\Activate.ps1
```

Install the required packages:

```bash
pip install -r requirements.txt
```

## Running the Project

Run the relevant Python scripts from the project root directory:

```bash
python AMR_Lens_cipro_check.py
```

```bash
python AMR_Lens_cipro_refine.py
```

```bash
python AMR_Lens_clean.py
```

```bash
python AMR_Lens_extras.py
```

The scripts perform the respective analysis and processing tasks. Generated results and visualizations are stored in the `outputs/` directory.

## Data and Code Availability

The source code and input datasets are available in this public GitHub repository.

Repository: https://github.com/r1s4av/AMR-Lens

The large genotype dataset is stored using Git LFS.

Original dataset sources and their applicable licences should be consulted when reusing or redistributing the input data.

## License

This project is distributed under the MIT License. See the `LICENSE` file for details.
