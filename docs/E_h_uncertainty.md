# What accuracy in β is useful? Sourced uncertainties of E, h and D

*Started 1 Dec 2026 for paper plan F10 (class thresholds) and F7 (literature). Every number in sections 1–3 is from a source I have read. Values that Marchenko et al. (2013) cite from older work are marked "via M13". The original sources have not been checked and must be verified before they are cited directly. Anything derived here, rather than taken from a source, is labelled **derived**.*

## 0. Why E and h

The inversion estimates the non-dimensional rigidity

β = D / (ρ_w g H⁴),  with  D = E h³ / [12 (1 − ν²)],

where H is the water depth (known) and ρ_w, g are constants. So, to first order (**derived**):

δln β = δln E + 3 δln h + 2ν² / (1 − ν²) · δln ν.

An error in β therefore passes straight into E if h is known independently, and is amplified three times into h if E is assumed. ν matters little. Over the measured range ν = 0.31–0.35 (section 1), (1 − ν²) changes by only ±1.5 % (**derived**).

## 1. The effective Young's modulus E of sea ice is poorly known

Reported values depend strongly on the method, the brine volume, the temperature and the loading rate. The values below are as compiled in M13's introduction.

| Method | E | Conditions | Source |
|---|---|---|---|
| Dynamic (mostly small, homogeneous samples) | 6 → 10 GPa | brine volume falling from 100 ppt to 0 | Cox & Weeks (1988), via M13 |
| Flexural waves, in situ | 1.7–5.7 GPa | — | Weeks & Assur (1967), via M13 |
| Body waves, in situ | 1.7–9.1 GPa | — | Weeks & Assur (1967), via M13 |
| Ultrasound, first-year and multi-year ice | 2.7–8.95 GPa (ν 0.31–0.35) | — | Bogorodskii (1958), via M13 |
| Static beams, lowest brine content | up to 5 GPa | — | Vaudrey (1977), via M13 |
| Static beams and cantilevers | < 0.5 GPa | loading rate < 10 kg cm⁻² s⁻¹, −1.5 °C | Tabata et al. (1967), via M13 |
| Cyclic lifting of an ice block, in situ | ≈ 2 GPa | first-year ice 1.75 m thick, period ≈ 10 s, McMurdo Sound | Fox et al. (2001), via M13 |
| Borehole jack, in situ | 0.15–1.3 GPa | −0.5 °C to −24 °C, Van Mijenfjorden | Instanes (1980), via M13 |
| Cyclic lab compression | 1.3 → 5 GPa over 35 cycles, then back | −10 °C, strain rate 10⁻³ s⁻¹ | Høyland et al. (2009), via M13 |
| Flexural-gravity waves (pressure under the ice), in situ | mean 0.77 GPa, up to 1.6 GPa | h = 0.94 m, brine volume ≈ 100 ppt, Tempelfjorden | M13 |

M13 takes E = 2 GPa and ν = 0.33 as representative values. Poisson's ratio is stable at 0.31–0.34 (M13). It rises towards 0.5 only at very low loading rates (Murat & Lainey 1982, via M13).

**Takeaway.** Published effective moduli span about 0.15–10 GPa, nearly two orders of magnitude. Even in-situ wave-based methods, the closest to ours, report ranges of a factor of 3–5.

## 2. The intrinsic modulus is not the uncertain part

Gammon et al. (1983) measured the five elastic stiffness constants of ice Ih by Brillouin spectroscopy. They used small homogeneous regions (down to about 0.2 mm) of artificial, glacial, lake and sea ice. At −16 °C:

c₁₁ = 139.29 ± 0.41,  c₁₂ = 70.82 ± 0.39,  c₁₃ = 57.65 ± 0.23,  c₃₃ = 150.10 ± 0.46,  c₄₄ = 30.14 ± 0.11  (10⁸ N m⁻²).

These are uncertainties of about 0.3–0.7 %. The *local* constants were the same in all four kinds of ice. The authors note that the *bulk* properties of natural ice are modified by grain texture and inclusions (air, brine, cracks).

**Takeaway.** The large spread in section 1 is not ignorance of ice's elasticity. It is the variability of the effective, bulk modulus of real sea ice. That bulk quantity is exactly what an in-situ inversion of β measures, so measuring it well in situ is worthwhile.

*Not yet extracted:* Gammon et al. also derive Young's modulus for isotropic polycrystalline ice, in their later sections. Read pp. 440–460 before quoting a value.

## 3. Accuracy of an existing in-situ, wave-based method for D

M13 estimate D from the ratios of water-pressure amplitudes at two or three depths under the ice. Their error analysis takes relative errors of ±5 % in the measured pressure ratios and the frequency (h = 1 m, water depths 50–1000 m). It gives:

- relative error in D **≤ 20 %** for ω₀ > 0.6 s⁻¹ (period < 10.5 s), sensors at 2, 10 and 15 m (their Fig. 3);
- ≤ 20 % for ω₀ > 0.7 s⁻¹ with the top sensor at 5 m (Fig. 4);
- **≤ 30 %** for ω₀ > 0.2 s⁻¹ with one sensor just below the ice (Fig. 6);
- the error grows rapidly at longer periods.

**Field test** (Tempelfjorden, February 2011, waves excited by an icefall):
- The best estimate came from the 0.59–0.76 s⁻¹ part of the spectrum: mean E = **0.77 GPa**, with values up to 1.6 GPa across frequencies.
- An empirical brine-volume formula (Vaudrey 1977, as given by M13), E = 5.31 − 0.436 √ν_b (GPa, with ν_b the brine volume in ppt), gives **0.88 GPa** for ν_b = 103.1 ppt.
- The two differ by about 13 % (**derived**).

**Takeaway.** About 20 % (best case) to 30 % in D is a sourced benchmark for current in-situ wave-based estimation.

## 4. Thickness h: still to be sourced

Needed: the typical accuracy of drilling, EM induction, upward-looking sonar and altimetry thickness, for level first-year ice and in the MIZ. Neither paper gives it. M13 report a single drilled value, 94 cm, with no uncertainty.

*Placeholder.* This decides how much of an error in β can be attributed to E when h is measured independently.

## 5. Proposed justification of the accuracy classes (for discussion with R. Verrinder)

**System requirement.** The total error should satisfy e_β ≤ 20 %: at least as good as the best case of an existing in-situ wave method for D (M13, section 3), and much finer than the spread of published E (section 1).

**Per-source allocation (an error budget).** Each study varies one error source at a time: draught, sensor position, timing, gain, tilt, directional energy, truncation and noise floor. A deployment has all of them at once, plus physics the model leaves out. Independent errors add roughly in quadrature, so (**derived**):

| Allowed per source | 10 sources combined | 16 sources combined |
|---|---|---|
| 5 % | ≈ 16 % | 20 % |
| 10 % | ≈ 32 % | 40 % |
| 20 % | ≈ 63 % | 80 % |

This gives:
- **Identifiable:** e_β ≤ 5 % per source. Around ten such sources together still meet the 20 % requirement.
- **Marginal:** e_β ≤ 20 % per source. This one source alone uses the whole system budget.
- **Not identifiable:** above 20 %. This one source alone makes the result no better than existing methods.

These are the values already in `cfg.classAccuracy`. They are now motivated rather than round numbers.

**An illustration of what 20 % means physically (derived, from the Vaudrey formula as given by M13).** Near ν_b = 100 ppt, E ≈ 0.95 GPa. A 20 % lower E (0.76 GPa) corresponds to ν_b ≈ 109 ppt, a difference of about 9 ppt in brine volume. A 5 % difference corresponds to about 2 ppt.

**Rules for using these levels.**
- e_β is reported continuously on the 1 / 5 / 10 / 20 % ladder, so a reader can apply their own requirement.
- The levels are fixed on this argument, before results are judged against them. Relaxing them would change at least one headline result: D3b's best four-sensor layout has e_β = 18.4 %. Any change has to be argued from the requirement, not from that outcome.
- One combined-error example, with realistic values of every source together, is to be shown against the 20 % requirement. The saved bias vectors make this cheap.

## 6. Open items

1. A thickness-uncertainty source (section 4).
2. Gammon et al.'s isotropic polycrystalline E (section 2).
3. Verify the secondary citations (Cox & Weeks 1988; Weeks & Assur 1967; Bogorodskii 1958; Vaudrey 1977; Tabata et al. 1967; Fox et al. 2001; Instanes 1980; Høyland et al. 2009; Murat & Lainey 1982) in their originals before citing them directly.
4. Other in-situ D or E estimates from waves in ice, to confirm or replace the 20 % benchmark.
5. Agree the per-source / system framing with R. Verrinder.

## References (read)

- **[M13]** Marchenko, A., Morozov, E. and Muzylev, S. (2013). Measurements of sea-ice flexural stiffness by pressure characteristics of flexural-gravity waves. *Annals of Glaciology* 54(64), 51–60. doi:10.3189/2013AoG64A075
- Gammon, P. H., Kiefte, H., Clouter, M. J. and Denner, W. W. (1983). Elastic constants of artificial and natural ice samples by Brillouin spectroscopy. *Journal of Glaciology* 29(103), 433–460. doi:10.3189/S0022143000030355
