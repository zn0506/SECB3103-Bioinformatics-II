
# SECB3103 — Bioinformatics II

![Python](https://img.shields.io/badge/Python-3.11-blue)
![Streamlit](https://img.shields.io/badge/Framework-Streamlit-red)
![Status](https://img.shields.io/badge/Status-Ongoing-green)

## Overview

This repository contains laboratory exercises, assignments, and
application development work completed for SECB3103 Bioinformatics II
at Universiti Teknologi Malaysia (UTM).

The coursework focuses on computational approaches to biological data
retrieval, sequence analysis, and bioinformatics applications using
Python.

## Student Information

| Information | Details |
|---|---|
| Name | Wong Zi Ning |
| Matric Number | A24CS0313 |
| Course | SECB3103 — Bioinformatics II |
| Academic Session | 2026/2027 — Semester 1 |
| University | Universiti Teknologi Malaysia |

## Coursework

| Module | Description | Status |
|---|---|---|
| [Lab 1](01/) | Protein Retrieval and Analysis | Completed |
| [Lab 2](02/) | Pairwise Sequence Alignment | Completed |
| [Lab 3](03/) | Exact Sequence Matching (Naive & Boyer–Moore) | Completed |
| [Assignment 1](A1/) | Protein Conservation and Network Connectivity | Completed |

Additional laboratory exercises and assignments will be added
throughout the semester.

## Repository Structure

```text
SECB3103-Bioinformatics-II/
├── .streamlit/          # Application configuration
├── 01/                  # Laboratory 1
├── 02/                  # Laboratory 2
├── 03/                  # Laboratory 3
├── A1/                  # Assignment 1
├── .gitignore
├── app.py               # Main application entry point
├── requirements.txt     # Project dependencies
└── README.md
```

## Getting Started

### 1. Clone the repository

```bash
git clone https://github.com/zn0506/SECB3103-Bioinformatics-II.git
cd SECB3103-Bioinformatics-II
```

### 2. Install dependencies

```bash
python -m pip install -r requirements.txt
```

### 3. Launch the application

```bash
python -m streamlit run app.py
```

The integrated application provides access to the available
laboratory and assignment modules through a unified interface.

## Testing

Run the Assignment 1 automated tests:

```bash
python -m pytest A1/tests -v
```

Run the Lab 2 alignment verification:

```bash
python 02/test_alignment.py
```

Run the Lab 3 sequence matching tests:

```bash
python -m pytest 03/test_matching.py -v
```

## Documentation

Detailed implementation notes, methodologies, and instructions
are provided within the corresponding coursework directories.

- [Assignment 1 Documentation](A1/README.md)

## Technologies

- Python
- Streamlit
- Pandas
- NumPy
- NetworkX
- SciPy
- Matplotlib
- Biopython
- Pytest

## Repository Status

This repository is maintained for academic purposes and will be
updated progressively throughout the semester.
