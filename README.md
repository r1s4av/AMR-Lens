
# AMR-Lens

## Project Overview

AMR-Lens is a research-oriented project for antimicrobial resistance (AMR) prediction using rule-based approaches and machine learning techniques.

The project compares the performance of rule-based prediction methods with Random Forest (RF) models for predicting antibiotic resistance, including evaluation on unseen studies.

## Objectives

- Analyse antimicrobial resistance data.
- Implement rule-based prediction approaches.
- Apply machine learning using Random Forest.
- Compare prediction performance across different evaluation settings.
- Evaluate model generalisation on unseen studies.

## Technologies Used

- Python
- Pandas
- NumPy
- Scikit-learn
- Matplotlib
- SciPy

## Project Structure

```text
AMR-Lens/
├── AMR_Lens_cipro_check.py
├── AMR_Lens_cipro_refine.py
├── AMR_Lens_clean.py
├── AMR_Lens_extras.py
├── requirements.txt
├── README.md
├── LICENSE
└── outputs/
```

## Results

### Gentamicin

| Method | Performance (%) |
|---|---:|
| Rule – random | 96.3 |
| Rule – unseen studies | 96.6 |
| RF – all genes, unseen studies | 84.3 |

## Installation

Clone the repository:

```bash
git clone https://github.com/r1s4av/AMR-Lens.git
cd AMR-Lens
```

Install dependencies:

```bash
pip install -r requirements.txt
```

## Running the Project

Run the relevant Python scripts:

```bash
python AMR_Lens_cipro_check.py
python AMR_Lens_cipro_refine.py
python AMR_Lens_clean.py
python AMR_Lens_extras.py
```

## Data Availability

The original input datasets are not included in this repository. Generated results and figures are provided where applicable.

## License

This project is licensed under the MIT License.
