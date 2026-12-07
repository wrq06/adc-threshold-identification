# Threshold identification for ADCs from shifted histograms

**Wang, Ruiqi · Xi’an Jiaotong-Liverpool University · 6 December 2026**

[中文导读](README.zh.md)

How precisely can an ADC transition spacing be measured when the stimulus distribution is unknown and the offset DAC is imperfect? This AI-assisted research note gives mathematical guarantees, reference implementations and synthetic experiments. External review and hardware validation are pending.

## Optimal numbers of precision voltages

The [paper](precision-voltage-budget.pdf) proves a fourth-power law for the number of predetermined, precisely calibrated DAC settings and constructs an acquisition protocol. In the 95% example with a 1 V span, 26 precise settings suffice to guarantee a 1 mV error radius in at most 1,478,839,027 fresh conversions. The worked budgets concern one threshold spacing and require independent physical voltage and source-coverage calibration. [Chinese guide and figures](PRECISION.zh.md) · [Reproduction package](precision-budget-reproduction.zip)

## Precision references, stimulus shape and resolution

The [calibration manuscript](anchor-calibration.pdf) proves the exact cost of treating some DC settings as precision references. On a 33-setting DAC with three previously trimmed voltages, 20 predetermined meter readings and one reading selected after the histograms give the same single-device worst-case half-tick accuracy. The [stimulus-shape manuscript](stimulus-shape.pdf) gives a tight population formula for a source with a calibrated log-density slope. For a log-concave source with a calibrated density floor on a fixed physical span V, the population radius has order V/M² and reaching it at high confidence costs order M⁴ log(1/α) fresh conversions.

The [drift and finite-conversion supplement](voltage-drift.pdf) proves the joint dependence on grid resolution, bounded setting-dependent input-voltage distortion, and the total number of fresh conversions. See the figure on its first page for the three precision regimes.

[中文结果与未解决问题](RESULTS.zh.md) · [Source, proof supplements, code and data](anchor-study-reproduction.zip) · [Interactive layout explorer (download to run offline)](calibration-explorer.html) · [Bench protocol](BENCH-PROTOCOL.zh.md)

The archive contains the sources of all three papers, exact designs through span 98, finite-sample measurement examples, independent validators and published-data diagnostics. From the extracted directory run `python replay.py` or `python replay.py --audit`. The field data serve as an assumption check. Independent silicon validation and peer review remain pending.

## Main results

| Acquisition assumptions | What follows |
|---|---|
| Shared strictly increasing continuous stimulus CDF, exact offset DAC, population histograms | Ordering the shifted transition voltages characterizes the compatible thresholds, including ties. With two transitions, a gap of G in the offset-difference grid gives worst-case radius G/2 under the assumptions in the proofs. |
| Finite fresh samples, unrestricted stimulus scale, spacing in (0,L] | The uniform minimax expected absolute error is exactly L/2 for any finite conversion budget. An arbitrarily broad Gaussian makes two very different spacings nearly indistinguishable. Particular data can still be informative. |
| Finite fresh samples and a calibrated density floor ρ, exact shifts | With at least n conversions per setting, m settings, and confidence 1−α, the spacing radius is at most max(G/2, √(2 log(2m/α)/n)/ρ). Explicit two-model lower bounds quantify what cannot be improved. Constants and parameter regimes appear in the proof; dependence on a growing number of settings is open. |
| Fresh samples allocated adaptively across a fixed calibrated offset menu | For a single spacing, any target diameter t from G to L is attainable at confidence 1−α with O(log(1/α)/(ρt)²) total conversions, with a universal constant. Under the stated two-model lower-bound conditions this gives a matching statistical rate and, with sufficient budget, the exact G/2 floor. Switching and settling time per setting are outside the cost model. |
| Each setting has one common, bounded calibration error | A sparse system with O(Km) constraints represents the joint threshold region for K transitions. Separate spacing intervals can admit mutually incompatible combinations. Unknown offset gain can also keep different spacings indistinguishable even with unlimited data. |
| The same analog sample can be repeated across settings with bounded error | A discordant code comparison gives a deterministic inequality. With a density floor, the one-sided allowance for observing no discordance decreases on the order of 1/N for N iid held inputs. This concerns the allowance; voltage-grid and repeatability terms remain. |

![Joint spacing region under shared offset errors](joint-region.png)

## Run a measurement

From the repository root, Python 3 with the standard library suffices for this example.

~~~sh
python adc_intervals.py example.json 0 1
~~~

The JSON contains raw code counts per setting in ascending code order and a calibrated lower and upper voltage shift per setting. Use a common voltage unit. Transition indices start at zero. The example returns the open interval (0, 5/4) in offset ticks at nominal 95% simultaneous confidence. A null bound means unbounded. The small exact solver uses Fourier–Motzkin elimination; its runtime can grow quickly. The sparse graph checks membership without enumerating the projected inequalities. The CLI projects the probability bands without a stimulus density floor.

## Evidence

Synthetic experiments used five transitions, six offsets, three stimulus laws and 1,000 repetitions per condition. Under one alternating calibration error of ±0.2 offset ticks, neglecting the error led to 0/1,000 simultaneous coverages at the largest sample size for each of the three laws. The conservative error-aware intervals covered all ten spacings in 1,000/1,000 trials per law. Theoretical coverage and these empirical rates have different interpretations. Simulated results and conditions are given in the experiment note.

![Interval widths across stimulus distributions](interval-widths.png)

[Proofs, software, figures and data](adc-research.zip) · [Statistical bounds](statistical-bounds.md) · [Adaptive budget theorem](adaptive-budget.md) · [Calibration ambiguity](calibration.md) · [Paired protocol](paired.md) · [Related work](PRIOR-ART.md) · [Bench validation protocol](BENCH.md)

The archive preserves source directories and includes a replay script. From the extracted directory run `python replay.py` for the core exact checks and `python replay.py --sim` to regenerate the simulation output (NumPy and SciPy). The optional plots use Matplotlib. The C++20 design enumerator verifies the minimum acquisition counts at fixed DAC span. For the single-erasure case, the 13-setting pattern is a reproduction of Kunchala and Patwari's published array. The two-erasure optimum is given as a reproducible calculation; priority is unestablished.

© 2026 Ruiqi Wang. All rights reserved in author-owned material. Public download and citation are permitted. Third-party material retains its original rights.
