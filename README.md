<div align="center">
<h1><code>FastFolding.jl</code></h1>
<h4><i>The Fast Folding Algorithm, in Julia.</i></h4>
<br/>

![License][license]
![GitHub Stars][stars]
[![Gitmoji Badge][gitmoji_badge]][gitmoji]
[![Code Style: Blue][blue_badge]][blue]
[![Code Style: Runic][runic_badge]][runic]

<br/>
</div>

<div align="justify">

This package searches time series for periodic signals, such as pulsars, with the **Fast Folding Algorithm** (FFA). It is a Julia port of [**`riptide`**][riptide] (up to v0.3.2), and follows [**Morello et al. (2020)**][paper], MNRAS 497, 4654. The variable names in the code follow the notation of the paper wherever possible. The package works on time series in memory: reading data from files is left to packages like [**`PRESTOFiles.jl`**][prestofiles] and [**`SIGPROCFiles.jl`**][sigprocfiles].

## Usage

```julia
using FastFolding

# x is a time series sampled every τ seconds, e.g. a dedispersed time series.
x′, pg = ffasearch(x, τ; Pmin = 1.0, Pmax = 30.0)

peaks = findpeaks(pg)                      # Peaks at every boxcar width, brightest first.
clusters = clusterpeaks(peaks, tobs(pg))   # Grouped by frequency, one cluster per signal.
tops = first.(clusters)                    # The brightest peak of each cluster.
flags = flagharmonics(tops, tobs(pg))      # `nothing`, or (fundamental index, frequency ratio).

for (peak, flag) ∈ zip(tops, flags)
    isnothing(flag) && println("P = $(peak.P) s, S/N = $(peak.S), duty cycle = $(peak.δ)")
end
```

`ffasearch` dereddens (with a running median) and normalises the time series before computing its periodogram. To do these steps yourself, use `deredden`, `normalise` and `periodogram`. The building blocks are also exported: `ffa`/`ffa!` (the FFA transform), `snr`/`snr!` and `Boxcars` (the boxcar S/N), `crunch` (downsampling by a real factor, from [**`Crunch.jl`**][crunch]) and `dsmoments` (the noise moments of downsampled data), and `runmed`/`fastrunmed` (running medians). The periodogram is computed in parallel over its downsampling passes, so start Julia with several threads (e.g. `julia -t 4`) to speed it up.

## How it works

The FFA folds a time series of $N$ samples into $m = \lfloor N / p \rfloor$ periods of $p$ bins each, and then computes, in $O(N \log m)$ time, all $m$ folds with a total drift of $s = 0, 1, \dots, m - 1$ bins over the $m$ periods. These have trial periods of

$$P(s) = \frac{\tau p^{2}}{p - s / (m - 1)},$$

which cover $[p, p + 1)$ samples. When the data hold only one period ($m = 1$), the single fold is a trial at exactly $p$ samples. To search for periods from $P _{\mathrm{min}}$ to $P _{\mathrm{max}}$, the time series is folded into $p \in [p _{\mathrm{min}}, p _{\mathrm{max}}]$ bins, after downsampling it by geometrically increasing factors $f = f _{0} r^{i}$, where $f _{0} = P _{\mathrm{min}} / (\tau p _{\mathrm{min}})$ and $r = (p _{\mathrm{max}} + 1) / p _{\mathrm{min}}$. Each folded profile is then matched with boxcars of $w$ bins, for widths from one bin to a duty cycle of $\delta _{\mathrm{max}}$. The template has height $h$ on the pulse and $-b$ elsewhere, with zero mean and unit norm:

$$h = \sqrt{\frac{p - w}{p w}}, \qquad b = \frac{w h}{p - w}, \qquad \mathrm{S/N} = \frac{(h + b) \Delta _{\mathrm{max}} - b \Sigma}{\sigma _{w}},$$

where $\Delta _{\mathrm{max}}$ is the largest sum of $w$ consecutive bins and $\Sigma$ is the sum of all bins. Downsampling by a non-integer factor makes adjacent samples share an input sample, so their noise is correlated. The noise in the S/N is therefore

$$\sigma _{w} = \sqrt{m \left( \sigma _{f}^{2} + 2 c _{f} A _{1}(w) \right)}, \qquad A _{1}(w) = 1 - \frac{p}{w (p - w)},$$

where $\sigma _{f}^{2}$ and $c _{f}$ are the variance and lag-1 covariance of a downsampled sample (`dsmoments`), and $A _{1}(w)$ is the lag-1 autocorrelation of the template, as in `riptide` v0.3.0 onwards. Peaks are found above a threshold fit, as a polynomial in $\log f$, to the median and spread of the S/N in segments of frequency, and harmonics are flagged by their frequency ratios and S/N.

## Notation

| Symbol | Meaning |
| :----: | :------ |
| $N$ | The number of samples in the time series. |
| $\tau$ | The sampling time, in seconds. |
| $f$ | The downsampling factor (a real number $\geq 1$). |
| $p$ | The number of bins in a folded profile. |
| $m$ | The number of periods folded (rows of the FFA transform). |
| $s$ | The total shift across the $m$ periods, in bins. |
| $P$ | A trial period, in seconds. |
| $w$ | A boxcar width, in bins; $\delta = w / p$ is the duty cycle. |
| $h$, $b$ | The height and baseline of the boxcar template. |
| $\sigma _{f}^{2}$, $c _{f}$ | The variance and lag-1 covariance of the noise in a downsampled sample. |
| $\sigma _{w}$ | The standard deviation of the noise in the S/N of a boxcar of width $w$. |
| $S$ | The S/N. |

## Differences from `riptide`

- There is no file input/output, no multi-DM pipeline, no command-line interface, and no plotting.
- Harmonics are flagged without riptide's dispersion measure criterion, since the search works on one time series at a time.
- Arrays are column-major, so the FFA transform works on $p \times m$ matrices, with each period a column.

</div>

[paper]: https://doi.org/10.1093/mnras/staa2291
[gitmoji]: https://gitmoji.dev
[riptide]: https://github.com/v-morello/riptide
[crunch]: https://github.com/astrogewgaw/Crunch.jl
[prestofiles]: https://github.com/astrogewgaw/PRESTOFiles.jl
[sigprocfiles]: https://github.com/astrogewgaw/SIGPROCFiles.jl
[gitmoji_badge]: https://img.shields.io/badge/gitmoji-%20😜%20😍-FFDD67.svg?style=for-the-badge
[stars]: https://img.shields.io/github/stars/astrogewgaw/FastFolding.jl?style=for-the-badge
[license]: https://img.shields.io/github/license/astrogewgaw/FastFolding.jl?style=for-the-badge
[blue]: https://github.com/JuliaDiff/BlueStyle
[blue_badge]: https://img.shields.io/badge/code%20style-blue-4495d1.svg?style=for-the-badge
[runic]: https://github.com/fredrikekre/Runic.jl
[runic_badge]: https://img.shields.io/badge/code_style-%E1%9A%B1%E1%9A%A2%E1%9A%BE%E1%9B%81%E1%9A%B2-black?style=for-the-badge
