# K*(892) yields with event mixing

The K*(892) is broad and sits on a large background of random Kπ pairs. This ROOT macro simulates such events, estimates the background by event mixing and extracts the K* yield in four multiplicity classes. The number of K* put in is known, so the result can be checked.

There are 100,000 events with random pions and kaons, and half of them also contain a K* decay. Kaons and pions from the same event are paired, then the same is done with tracks from different events of the same class. The mixed pairs are scaled to match in the sidebands (below 0.76 and above 1.02 GeV) and subtracted. The yield is counted between 0.80 and 0.98 GeV.

![Signal](plots/Kstar_signal.png)

| Multiplicity class | put in | measured | signal / background |
|---|---|---|---|
| 0 (lowest) | 11276 | 10123 ± 786 | 4.4% |
| 1 | 11357 | 9963 ± 1161 | 2.0% |
| 2 | 11267 | 9706 ± 1537 | 1.1% |
| 3 (highest) | 11171 | 11821 ± 1907 | 0.9% |

All four agree within 1.5 standard deviations. The error grows with multiplicity because the number of random pairs rises much faster than the signal.

The yields should come out slightly low, since the tails of the K* reach into the sidebands and part of the signal is subtracted with the background. Fitting a Breit-Wigner plus background would avoid that. The simulation has perfect particle identification, no charge selection and no detector, and the K* is the only resonance in it.

```
root -l -b -q RunAnalysis.C
```
