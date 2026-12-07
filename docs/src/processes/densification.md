```@meta
CurrentModule = Chion
```

# Densification

`go_densification!` updates layer density. The low-density scheme is chosen
with the `densification_scheme` slot of [`Params`](@ref)
([`BESSIDensification`](@ref)`()`, the default, or
[`HTESSELDensification`](@ref)`()`); firn above 550 kg m⁻³ always follows Barnola et al. (1991).

## Common Update Rule

For each active layer, the code computes a density tendency ``\dot{\rho}`` and
then applies

```math
\rho^{n+1} =
\min\left(
\rho_i,\;
\max\left(\rho^n,\; \rho^n + \dot{\rho}\Delta t\right)
\right).
```

The update is nondecreasing and capped at ice density ``\rho_i``.

The overburden pressure used by the densification laws is

```math
\sigma = g\left(M_{\mathrm{above}} + \frac{m}{2}\right),
```

with `g = 9.81 m s^-2`.

## Low-Density Branch (`rho < 550 kg m^-3`)

### BESSI Option (`BESSIDensification`)

The BESSI-style tendency is

```math
\dot{\rho} =
0.011
\exp\!\left(-\frac{10160}{8.314\,T}\right)
(\rho_i - \rho)\max(A_t, 0),
```

after Herron and Langway (1980), where ``A_t = \max(P_{\mathrm{snow}}, 0) +
P_{\mathrm{rain}}`` is the accumulation rate in kg m⁻² s⁻¹ of the current step
and ``T`` the layer temperature. Snow below 550 kg m⁻³ therefore densifies only
in steps with precipitation.

### HTESSEL Option (`HTESSELDensification`)

The HTESSEL-style tendency is

```math
\dot{\rho} = \rho \left(\frac{\sigma}{\eta} + \xi \right),
```

with

```math
\eta = 3.7\times 10^7
\exp\!\left(8.1\times 10^{-2}(T_0 - T) + 1.8\times 10^{-2}\rho\right),
```

and

```math
\xi = 2.8\times 10^{-6}
\exp\!\left(-4.2\times 10^{-2}(T_0 - T) - 0.046\max(0,\rho - 150)\right).
```

The coefficient 0.046 m³ kg⁻¹ follows CLM (Oleson et al., 2013). Dutra et al. (2010) give
460 m³ kg⁻¹, with which thermal metamorphism vanishes above 150 kg m⁻³.

When HTESSEL is active, retained liquid water can also compact low-density snow
after the energy, melt, and percolation updates:

```math
\rho^{new} =
\min\left(
\rho_i,\;
\max\left(\rho,\; \rho + \rho\frac{\Delta m_w}{m}\right)
\right),
\qquad
\Delta m_w = \max\left(m_w^{after} - m_w^{before}, 0\right).
```

Here ``m_w^{before}`` is the liquid water saved before the energy solve, and the
compaction applies only to layers below 550 kg m⁻³.

## Intermediate-Density Branch (`550 <= rho < 800 kg m^-3`)

The code uses

```math
\dot{\rho} =
25400
\exp\!\left(-\frac{60000}{8.314\,T}\right)
\rho\,f(\rho)\,(\Delta P)^3,
```

with

```math
f(\rho)=10^{-29.166(\rho/\rho_i)^3 + 84.422(\rho/\rho_i)^2 - 87.425(\rho/\rho_i) + 30.673}.
```

The effective pressure is

```math
\Delta P = P_{\mathrm{ice}} - P_{\mathrm{bubble}},
```

where

```math
P_{\mathrm{ice}} = \frac{9.81\,(M_{\mathrm{above}} + m/2)}{10^6}
```

and

```math
P_{\mathrm{bubble}}=
\frac{P_{\mathrm{atm}}}{10^6}
\left(
\frac{(1/\rho_e-1/\rho_i)}{(1/\rho-1/\rho_i)}-1
\right).
```

The current implementation uses `rho_e = 815 kg m^-3` and `P_atm = 101325 Pa`
internally. ``P_{\mathrm{bubble}}`` is zero for ``\rho \le \rho_e`` (no closed
pores), so in practice it acts only in the high-density branch below.

## High-Density Branch (`rho >= 800 kg m^-3`)

The same Arrhenius prefactor is used with the alternative shape factor

```math
f(\rho)=\frac{3}{16}\,
\frac{1-\rho/\rho_i}{
\left(1-(1-\rho/\rho_i)^{1/3}\right)^3}.
```

## API

```@docs
go_densification!
```

```@docs; canonical=false
_htessel_low_density_rate
_apply_htessel_liquid_water_compaction!
```
