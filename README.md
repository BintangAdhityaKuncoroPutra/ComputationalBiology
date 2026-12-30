# Does Passive Input Rescaling Explain Prefrontal Hyperexcitability in HIV-1 Transgenic Rats?

**Bintang Adhitya Kuncoro Putra** · Universitas Gadjah Mada  
Computational Biology (TBM263214) · 2026

[Paper (English)](PROYEK_KomBio_23-518604-TK-57118/Paper.pdf) · [Supplement](PROYEK_KomBio_23-518604-TK-57118/Supplementary.pdf) · [Notebook](PROYEK_KomBio_23-518604-TK-57118/kode/Bintang_Cerita_Neuron_HIV1_Morris_Lecar.ipynb) · [Data](PROYEK_KomBio_23-518604-TK-57118/kode/data/) · [LaTeX source](PROYEK_KomBio_23-518604-TK-57118/latex/)

Prefrontal neurons from HIV-1 transgenic (Tg) rats fired more spikes than controls at the same injected current in two published studies. We asked how much of this difference a model could predict using only the measured increase in input resistance.

## Archive and citation

[Zenodo DOI: 10.5281/zenodo.25799846](https://doi.org/10.5281/zenodo.25799846) · [GitHub release v1.0.0](https://github.com/BintangAdhityaKuncoroPutra/ComputationalBiology/releases/tag/v1.0.0)

Putra, Bintang Adhitya Kuncoro (2026). *Passive input rescaling and prefrontal excitability in HIV-1 transgenic rats* (v1.0.0). Zenodo. https://doi.org/10.5281/zenodo.25799846

## Project files

[Q1–Q10 and A1–A7 checklist](PROYEK_KomBio_23-518604-TK-57118/Checklist_Q1.pdf) · [Turnitin report](PROYEK_KomBio_23-518604-TK-57118/Paper%20-%20Turnitin.pdf)

The manuscript is 12 pages and the supplement is 6 pages. The Turnitin report records 2% overall similarity after excluding the bibliography, cited text and matches shorter than eight words.

The course submission ZIP uses lowercase filenames and places the paper, checklist, supplement and Turnitin report alongside the LaTeX and code directories. The separate student directory contains earlier coursework and is excluded from source archives.

## Main result

We fitted a heterogeneous Morris–Lecar population to control spike counts and held out the Tg counts for evaluation. Compared with applying the control model unchanged, scaling the input by the resistance ratio reduced prediction error in both datasets.

| Dataset | Tg/control resistance ratio | Reduction in RMSE (class I) |
| --- | ---: | ---: |
| Wayman et al. (2016) | 1.16 | 52% |
| Khodr et al. (2016) | 1.20 | 37% |

Above 200 pA, the model response leveled off while observed spike counts continued to rise. The improvement in prediction supports a contribution from passive input scaling. It does not establish that higher resistance alone causes the observed hyperexcitability.

## Reproduce the analysis

Use Python 3.12 and a fresh virtual environment. From a terminal, clone the repository and enter the project directory. If you downloaded a ZIP, extract it and open the folder named `PROYEK_KomBio_23-518604-TK-57118` before the installation step.

```bash
git clone https://github.com/BintangAdhityaKuncoroPutra/ComputationalBiology.git
cd ComputationalBiology/PROYEK_KomBio_23-518604-TK-57118
```

Install dependencies and run the full Python workflow from this directory.

```bash
python -m pip install -r kode/requirements.txt
python kode/reproduce.py
```

| Script in [kode/](PROYEK_KomBio_23-518604-TK-57118/kode/) | Role |
| --- | --- |
| [model.py](PROYEK_KomBio_23-518604-TK-57118/kode/model.py) | Defines the neuron equations |
| [dynamics.py](PROYEK_KomBio_23-518604-TK-57118/kode/dynamics.py) | Computes equilibria, stability and bifurcations |
| [population.py](PROYEK_KomBio_23-518604-TK-57118/kode/population.py) | Fits controls and predicts Tg responses |
| [sensitivity.py](PROYEK_KomBio_23-518604-TK-57118/kode/sensitivity.py) | Evaluates sensitivity to model parameters |
| [xppaut_batch.py](PROYEK_KomBio_23-518604-TK-57118/kode/xppaut_batch.py) | Checks numerical results when XPPAUT is installed |
| figures.py and figures_en.py | Generate figures in Indonesian and English |

**Figure outputs in v1.0.0.** Work in a separate copy. The workflow writes English figures to `versi_inggris/latex/fig/` and overwrites `latex/fig/` with Indonesian figures. When rebuilding the archived English manuscript, copy the regenerated English PDFs into `latex/fig/` before compiling.

**Repeat runs.** Use `python kode/reproduce.py --quick` only after the dynamics results are available. This skips `dynamics.py` and reruns the population, sensitivity and figure steps.

**Optional verification.** The driver checks for `xppaut` on the system path. Without it, the workflow relies on stored XPPAUT results. For a fresh graphical check on Debian or Ubuntu, install the additional tools and use the GUI option.

```bash
sudo apt install xppaut xvfb xdotool imagemagick
python kode/reproduce.py --gui
```

The driver covers the Morris–Lecar analysis.

## How the prediction works

For injected current $I$ and fitted gain $g$, the effective currents are

$$
J_{\mathrm{control}} = g I, \qquad J_{\mathrm{Tg}} = \rho_R g I, \qquad \rho_R = \frac{R_{\mathrm{Tg}}}{R_{\mathrm{control}}}.
$$

The resistance ratio comes from each study's membrane measurements. A larger ratio shifts the firing threshold to a lower injected current while preserving the model dynamics at a fixed effective current. Comparing these predictions with held-out spike counts tests where this simple scaling succeeds and where it breaks down.

## Data and Units

The spike counts in `fi_curves.csv` were read from Fig. 3A of Khodr et al. 2016 ([PMC4983475](https://pmc.ncbi.nlm.nih.gov/articles/PMC4983475/)) and Fig. 3b of Wayman et al. 2016 ([PMC4908633](https://pmc.ncbi.nlm.nih.gov/articles/PMC4908633/)). Only the saline groups are used. `NA` means that a symbol was hidden or too faint. The reading error is about 0.05 spikes for Wayman and 0.2 spikes for Khodr. `table1.csv` holds the membrane properties from Table 1 of each article. Please cite the original articles if you use these data.

Units: $V$ in mV, time in ms, model current $J$ in µA/cm², injected current $I$ in pA. The fitted gain $g$ is the only link between the two currents.

## Use of AI

AI tools assisted with brainstorming, code generation, preliminary analysis of results, and determining the direction of model revisions.
