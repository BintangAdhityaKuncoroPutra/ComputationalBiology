# Why Do HIV-1 Transgenic Rat Neurons Fire More?

**Bintang Adhitya Kuncoro Putra**
**Komputasi Biologi (TBM263214), Universitas Gadjah Mada, 2026**
**23/518604/TK/57118**

This repository is the companion to the paper *Does Passive Input Rescaling Explain Prefrontal Hyperexcitability in HIV-1 Transgenic Rats?* It holds the code, the data and every figure. This page tells the story behind them, one small step at a time.

## What Are We Asking?

Think of a **neuron** as a leaky bucket that fills with electric charge. Pour in current slowly and the charge leaks out again: nothing happens. Pour faster than it leaks and the level reaches a threshold, the neuron fires a **spike**, and the bucket starts over.

Two published studies did this experiment on real neurons from the rat prefrontal cortex. Neurons from HIV-1 transgenic rats (**Tg**) fired more spikes than control neurons for the same current. The same studies also found that Tg neurons have a higher **input resistance**, which means that their bucket leaks less.

You can probably see the temptation. If the bucket leaks less, then of course it fills faster. Maybe that is the whole explanation. So here is the question:

> **Is a Tg neuron just an ordinary neuron that "feels" a larger current, or did something else change too?**

That's what this repository works out.

![Overview of the study](docs/img/fig_overview.png)

## 1. From "More Spikes" to a Hypothesis We Can Test

A neuron only knows about the current that reaches its membrane. If a control neuron receives $J = gI$ when we inject a current $I$, the simplest story says that a Tg neuron receives the same thing multiplied by one number:

$$
J_{Tg} = \rho \, g \, I .
$$

The nice part is that we don't have to guess $\rho$. By Ohm's law it should be the ratio of the two input resistances, and both were published:

$$
\rho_R = \frac{R_{Tg}}{R_{control}} = 1.16 \ \text{(Wayman 2016)}, \qquad 1.20 \ \text{(Khodr 2016)} .
$$

So the hypothesis has no free knob for the Tg neurons. It can be wrong, and that is exactly what makes it worth testing.

## 2. Building One Neuron

We use the **Morris–Lecar model**, one of the smallest models that can still fire. It tracks only two things:

- **$V$**, the voltage across the membrane.
- **$w$**, the fraction of potassium channels that are open.

They push on each other. Calcium current drives $V$ up, a high $V$ slowly opens the potassium gate $w$, and an open gate pulls $V$ back down. That loop of "go up, then get pulled back" is a spike:

$$
C\dot V = J - g_L(V-E_L) - g_{Ca}\,m_\infty(V)(V-E_{Ca}) - g_K w (V-E_K), \qquad \dot w = \lambda(V)\,[w_\infty(V)-w] .
$$

Every script uses the same equations, which live in one place: [`kode/model.py`](kode/model.py).

## 3. When Does It Rest, and When Does It Fire?

With only two variables we can draw the whole life of the neuron on a flat map, the **phase plane**. Where the two nullclines cross, nothing changes: that's an equilibrium. If it is stable, the neuron rests. If it is not, the neuron keeps circling, and every lap is one spike.

![Phase planes](docs/img/fig_phase.png)

**Reading this graph.** The solid and dashed lines are the nullclines, and the thin curves are trajectories. A large black circle is a stable equilibrium, where the neuron can stay silent. In panels (c) and (e) there is no stable equilibrium left, so the trajectories settle on a loop and the neuron fires again and again.

The drive at which rest disappears is a **bifurcation**. We study two versions of the model, because neurons can lose their rest in two different ways:

| | Class II set | Class I set |
|---|---|---|
| How rest is lost | Hopf bifurcation | Saddle-node bifurcation |
| Firing at onset | Jumps straight to about 8 Hz | Starts near 0 Hz and grows smoothly |

## 4. A Question the Model Answers for Free

Before running anything, algebra already tells us what the hypothesis does. The current enters the equations only through $J$. So if we multiply the current by $\rho$, every bifurcation simply moves from $I_c$ to $I_c/\rho$, and the eigenvalues don't change at all.

In plain words: under this hypothesis a Tg neuron does everything a control neuron does, just at a smaller current. The graph is squeezed sideways, but its shape stays the same.

## 5. From One Neuron to Many

One model neuron fires 0, 1 or 2 spikes, never 1.4. The published data are averages over many neurons, so their curves are smooth. Real neurons also differ in size. We therefore build a **population** in which every neuron has a slightly different gain, and we compare its average with the published average.

Now comes the most important rule of the project:

> **The model is fitted to control neurons only. It never sees the Tg spike counts.**

It's like an exam. If the model had already seen the answers, a good score would mean nothing.

## 6. Opening the Envelope

We take the fitted control population, multiply the current by $\rho$, and only then compare it with the Tg data.

![Prediction test](docs/img/fig_prediction.png)

**Reading this graph.** Circles are control data (used for fitting), squares are Tg data (held out). The gray line is "nothing changed". The blue line multiplies the current by the resistance ratio, and it moves toward the squares without being told where they are.

| What we tried (class I population) | Wayman 2016 | Khodr 2016 |
|---|---|---|
| Resistance ratio | Error drops by 52% | Error drops by 37% |
| Resistance *and* distance to threshold | Predicts too many spikes | Predicts too many spikes |

So the higher resistance explains a substantial part of the extra spikes, but not all of them.

## 7. One Honest Problem, and Where It Comes From

Look at the shaded area in the lower panels above. Beyond 200 pA the real neurons keep firing faster, while our model levels off. Something is wrong there. Is it the hypothesis, or is it the model?

To find out, we repeated the test in a more detailed model with sodium channels, potassium channels and a slow current that provides adaptation:

![Sodium-potassium model](docs/img/figS_sodium.png)

With the same resistance ratio, the error above 200 pA falls from **5.45 to 0.46 spikes** in the best of three variants. The problem was the simple model, not the resistance idea. This step was added after we knew the main results, so please read it as exploration, not as proof. The details are in `supplementary.pdf`.

## 8. Can We Trust the Numbers?

Numbers from one program can be wrong in a consistent way, so we checked them with a second one. **XPPAUT** solves the same problem with a different method and shares no code with ours.

| Check | Result |
|---|---|
| Bifurcation points, Python against XPPAUT/AUTO | 7 of 7 agree within 0.001 µA/cm² |
| Spike counts, Python against XPPAUT | 20 of 20 identical |
| Spike counts when the time step is halved | 0 of 1040 changed |

And here is what we can *not* claim:

- The data are group averages read from published figures, not recordings of single neurons.
- The two studies cannot separate the resistance ratio from the other ratio statistically.
- Averages cannot rule out that ion channels changed as well.

## 9. Recap

Here's the path we walked:

```
Tg neurons fire more, and their resistance is higher
        |
"maybe they just feel a larger current"  ->  J_Tg = rho * g * I
        |
Morris-Lecar model  ->  when does one neuron rest, when does it fire?
        |
algebra  ->  rescaling moves every bifurcation, changes no eigenvalue
        |
population of different neurons  ->  fitted to control data only
        |
multiply by the resistance ratio  ->  predict Tg  ->  compare
        |
error drops by 52% and 37%  ->  a large part, but not everything
        |
(additional step)
        |
sodium-potassium model  ->  the failure above 200 pA disappears
```

## Run It Yourself

You need Python 3.12 or newer.

```bash
python -m pip install -r kode/requirements.txt
python kode/reproduce.py            # everything, about 20 minutes
python kode/reproduce.py --quick    # reuses the slow results, about 4 minutes
```

Each script answers one question of the story:

| Step | File | Question |
|---|---|---|
| 1 | `kode/dynamics.py` | When does one neuron rest, and when does it fire? |
| 2 | `kode/population.py` | Can a control population with a rescaled current predict Tg? |
| 3 | `kode/sensitivity.py` | Which parameters matter most? |
| 4 | `kode/xppaut_batch.py` | Does another program give the same answer? |
| 5 | `kode/figures.py`, `figures_en.py`, `fig1.py` | What does it look like? |
| 6 | `kode/extended.py`, `figures_ext.py` | Does the answer survive in a more detailed model? |

If you would rather read than run, start with the notebook [`kode/Bintang_Cerita_Neuron_HIV1_Morris_Lecar.ipynb`](kode/Bintang_Cerita_Neuron_HIV1_Morris_Lecar.ipynb). It builds everything from zero, runs in about a minute, and also works in Google Colab. Its narration is in Indonesian and its code is in English.

**XPPAUT is optional.** Without it, the stored results are used. On Debian or Ubuntu:

```bash
sudo apt install xppaut xvfb xdotool imagemagick
python kode/reproduce.py --gui      # also redraws the XPPAUT windows
```

## What Is in Here?

| Location | Content |
|---|---|
| `paper.pdf`, `supplementary.pdf` | The paper and its supplement (Indonesian) |
| `versi_inggris/` | The English edition with its LaTeX source |
| `cover_letter.pdf`, `highlights.pdf`, `checklist_Q1.pdf` | Submission documents and self-assessment |
| `latex/` | LaTeX source, figures (`fig/`) and every number as CSV (`hasil/`) |
| `kode/` | Notebook and Python scripts |
| `kode/data/` | Published membrane properties, digitized spike counts, reference list |
| `kode/xppaut/`, `kode/digitasi/` | XPPAUT files and the scripts that read the published graphs |

To compile the paper, run `pdflatex main`, `bibtex main`, then `pdflatex main` twice inside `latex/`.

## Data and Units

The spike counts in `fi_curves.csv` were read from Fig. 3A of Khodr et al. 2016 ([PMC4983475](https://pmc.ncbi.nlm.nih.gov/articles/PMC4983475/)) and Fig. 3b of Wayman et al. 2016 ([PMC4908633](https://pmc.ncbi.nlm.nih.gov/articles/PMC4908633/)). Only the saline groups are used. `NA` means that a symbol was hidden or too faint. The reading error is about 0.05 spikes for Wayman and 0.2 spikes for Khodr. `table1.csv` holds the membrane properties from Table 1 of each article. Please cite the original articles if you use these data.

Units: $V$ in mV, time in ms, model current $J$ in µA/cm², injected current $I$ in pA. The fitted gain $g$ is the only link between the two currents.

## Use of AI

OpenAI ChatGPT and Anthropic Claude assisted with literature search, model design, code, digitization, analysis and drafting. The author made the research decisions and takes responsibility for the content.
