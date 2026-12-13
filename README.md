# When entering one turn earlier changes escape into capture at a fold of cycles

**Haibo Lu · Shanghai Institute of Technology · December 14, 2026**

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25161851.svg)](https://doi.org/10.5281/zenodo.25161851)

[Read the paper](paper.pdf) · [Reproduce the results](REPRODUCE.md) · [Zenodo archive](https://doi.org/10.5281/zenodo.25161851)

## What the paper explains

Near a fold of periodic orbits, suppose we freeze the slow variables when a trajectory first reaches an observation threshold. A small change in the slow rate can move that first qualifying return **one full turn earlier**. The paper gives a sufficient condition for the resulting difference in accumulated slow drift to reverse the fate of the frozen trajectory: from escaping near the fold to being captured by an attracting cycle.

The criterion is stated for return maps with contracting directions, rather than for a particular oscillator. The paper proves robustness under small perturbations at fixed positive rates and gives a counterexample to rate-uniform robustness without further assumptions.

## A classical three-dimensional example

In a Hindmarsh–Rose neuron, the initial condition and threshold are fixed and only the slow rate changes. At the lower endpoint, freezing at the thirteenth voltage peak gives escape followed by convergence to rest. At the higher endpoint, the twelfth peak is the first qualifying peak and the frozen copy converges to an attracting cycle. Interval estimates cover the entire rate interval and certify a unique switch of the first qualifying peak.

The repository contains the A4 paper, LaTeX source, figures, interval-verification code, and the data used in the checks. See [the reproduction instructions](REPRODUCE.md) and [the literature notes](RELATED-WORK.md).

## Citation

Lu, H. (2026). *When entering one turn earlier changes escape into capture at a fold of cycles* (Version 1.0.0). Zenodo. [10.5281/zenodo.25161851](https://doi.org/10.5281/zenodo.25161851).
