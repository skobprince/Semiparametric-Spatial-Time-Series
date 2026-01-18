# Semiparametric Modeling of Spatial Time Series  
**Double Conditional Smoothing with SARMA and SFARIMA**

## Overview
This repository contains the core methodology and code developed for my Master’s thesis on **semiparametric modeling of high-frequency spatial time series**.  
The project combines **nonparametric mean surface estimation** using **Double Conditional Smoothing (DCS)** with **parametric spatial dependence models** to capture both **short- and long-memory behavior** in spatiotemporal data.

The full thesis document is not publicly shared due to academic considerations. This repository focuses on **methods, code structure, and empirical implementation**.

---

## Research Problem
High-frequency spatial time series (e.g. environmental data observed across locations) typically exhibit:
- Non-stationary mean behavior (trends and seasonality)
- Strong spatial and temporal dependence
- Short- or long-memory autocorrelation structures

Standard parametric models (ARMA, FARIMA) assume stationarity and are not well suited for such data without proper detrending.  
This project addresses the question:

**How effective is Double Conditional Smoothing (DCS) as a preprocessing technique for semiparametric modeling of spatial time series under short- and long-memory dependence?**

---

## Methodological Framework

The observed process is modeled as:
y_{ij} = m(x_{ij}) + \varepsilon_{ij}

- m(x_{ij}): unknown smooth mean surface (nonparametric)
- \varepsilon_{ij}: stationary spatial error process (parametric)

The modeling strategy follows a **two-stage semiparametric approach**:

### 1. Mean Surface Estimation (Nonparametric)
- **Double Conditional Smoothing (DCS)** is used to estimate and remove trends and seasonality.
- DCS decomposes 2D smoothing into two conditional steps, making it computationally efficient for large datasets.
- A local-polynomial extension (DCLP) is used to reduce boundary bias.

### 2. Dependence Modeling (Parametric)
After detrending, the residuals are modeled using spatial time series models:
- **SARMA** for short-memory dependence
- **SFARIMA** for long-memory dependence

This structure allows flexible modeling while preserving interpretability and scalability.

---

## Models Used

### Double Conditional Smoothing (DCS)
- Nonparametric estimator for smooth spatial mean surfaces
- Removes non-stationarity caused by trends and seasonality
- Efficient alternative to traditional 2D kernel smoothing
- Suitable for high-frequency spatial data

### Spatial ARMA (SARMA)
- Captures **short-memory** spatial dependence
- Separable structure (horizontal × vertical dimensions)
- Autocorrelation decays exponentially
- Applied to detrended residuals

### Spatial FARIMA (SFARIMA)
- Extends SARMA using **fractional differencing**
- Captures **long-memory** dependence
- Autocorrelation decays hyperbolically
- Suitable for persistent spatial processes

---

## Empirical Application
The framework is applied to **high-frequency air temperature data** recorded at two U.S. stations:
- Tucson, Arizona
- Monroe, Louisiana

The data exhibit strong seasonality, spatial dependence, and long-range persistence.  
Results show that:
- DCS effectively removes non-stationary mean behavior
- SARMA performs well under short-memory dependence
- SFARIMA provides superior fit when long-memory is present

---
## Data
The empirical analysis uses high-frequency air temperature data from U.S. Climate
Reference Network (CRN) monitoring stations. Due to licensing and size considerations,
raw data files are not included in this repository.


## Repository Structure
```text
├── code/
│   ├── smoothing/        # DCS and local polynomial smoothing
│   ├── diagnostics/      # ACF, spectral analysis, memory checks
│   ├── sarma/            # Short-memory spatial models
│   └── sfarima/          # Long-memory spatial models
│
├── results/
│   ├── figures/          # Surface plots, ACF visualizations
│   └── tables/           # Simulation and estimation outputs
│
├── docs/
│   └── thesis_summary.pdf (optional)
│
└── README.md
```
