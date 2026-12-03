# Interlayer Interaction Potential in TMD Heterostructures

## Overview

This project calculates the electron-hole interlayer interaction potential in transition metal dichalcogenide (TMD) heterostructures using MATLAB.

The numerical model is based on the dielectric screening formalism presented in:

M. Van der Donck and F. M. Peeters, *Interlayer excitons in transition metal dichalcogenide heterostructures*, Physical Review B **98**, 115104 (2018).

DOI: https://doi.org/10.1103/PhysRevB.98.115104

## Physical Model

The interlayer electron-hole interaction potential is calculated using

$$
V_{\mathrm{C}}(r,h)=
-\frac{e^2}{4\pi\varepsilon_0}
\frac{1}{\sqrt{r^2+h^2}}
$$

where \(r\) is the in-plane electron-hole separation, \(h\) is the interlayer distance, \(J_0\) is the zeroth-order Bessel function of the first kind, and \(\varepsilon(q)\) is the effective dielectric function.

The dielectric function for two polarizable layers is given by

$$
\begin{aligned}
\varepsilon(q)
={}&
\frac{
\varepsilon_b+\varepsilon_t+
(\chi_{2D}^{b}+\chi_{2D}^{t})q
}{2}
\cosh\left(
\sqrt{\frac{\varepsilon_r}{\varepsilon_z}}hq
\right)
\\[6pt]
&+
\frac{
\varepsilon_r\varepsilon_z+
(\varepsilon_b+\chi_{2D}^{b}q)
(\varepsilon_t+\chi_{2D}^{t}q)
}{
2\sqrt{\varepsilon_r\varepsilon_z}
}
\sinh\left(
\sqrt{\frac{\varepsilon_r}{\varepsilon_z}}hq
\right).
\end{aligned}
$$

Here, \(\varepsilon_b\) and \(\varepsilon_t\) are the dielectric constants of the bottom and top surrounding media, respectively. The parameters \(\varepsilon_r\) and \(\varepsilon_z\) describe the in-plane and out-of-plane dielectric response, while \(\chi_{2D}^{b}\) and \(\chi_{2D}^{t}\) are the two-dimensional polarizabilities of the layers.

For numerical stability, the implementation evaluates an exponentially scaled form of the dielectric function without directly calculating exponentially growing hyperbolic functions.

## Potential Curves

The simulation compares four interaction potentials:

1. **Blue solid line:** Interlayer potential with equal polarizabilities, $\chi_{2D}^{b}=\chi_{2D}^{t}=8\ \mathrm{nm}$.

2. **Red dashed line:** Interlayer potential with asymmetric polarizabilities, $\chi_{2D}^{b}=8\ \mathrm{nm}$ and $\chi_{2D}^{t}=0$.

3. **Green dash-dotted line:** Simplified single-sheet approximation with $\chi_{2D}^{b}=\chi_{2D}^{t}=2\ \mathrm{nm}$. This is an approximate representation and does not correspond to a full multilayer chalcogen-layer calculation.
4. **Black dotted line:** Intralayer Rytova-Keldysh potential evaluated at the effective separation

$$
r_{\mathrm{eff}}=\sqrt{r^2+h^2}.
$$

The intralayer Rytova-Keldysh potential is calculated using

$$V_{\mathrm{RK}}(r_{\mathrm{eff}})=-\frac{\pi e^2}{8\pi\varepsilon_0\kappa r_0}\left[H_0\left(\frac{r_{\mathrm{eff}}}{r_0}\right)-Y_0\left(\frac{r_{\mathrm{eff}}}{r_0}\right)\right]$$

where \(H_0\) and \(Y_0\) are the zeroth-order Struve and Bessel functions of the second kind, respectively, and

$$
r_0=\frac{\chi_{2D}}{2\kappa}.
$$

## Numerical Validation

The implementation is validated using the zero-polarizability limit. For

$$
\chi_{2D}^{b}=\chi_{2D}^{t}=0
$$

and

$$
\varepsilon_b=\varepsilon_t=\varepsilon_r=\varepsilon_z=1,
$$

the dielectric function reduces to

$$
\varepsilon(q)=e^{hq}.
$$

Consequently, the interlayer potential becomes the analytical Coulomb interaction

$$V_{\mathrm{C}}(r,h)=-\frac{e^2}{4\pi\varepsilon_0}\frac{1}{\sqrt{r^2+h^2}}$$

The MATLAB script compares the numerical result with this analytical expression and reports the maximum absolute error.

## Requirements

- MATLAB
- Numerical integration functions (`trapz`, `integral`)
- Bessel functions (`besselj`)

## How to Run

1. Download or clone this repository.
2. Open `Interlayer_Potential.m` in MATLAB.
3. Run the script.

The simulation calculates the interaction potentials, generates the comparison plot, performs the analytical validation test, and saves the results.

## Simulation Result

![Interlayer Interaction Potential](./Result/Interlayer_Potential_Fig2a.png)

## Output

The generated files are saved in the `Results` directory:

- `Interlayer_Potential_Fig2a.png` — high-resolution plot (300 dpi).
## Author

**Douman**  
PhD Student in Photonics  
University of Tabriz

Research Interests: Photonic Crystals, Nonlinear Optics, Excitonic Physics, and Scientific Computing.

## Reference

$$ Van der Donck, M., and Peeters, F. M. (2018). *Interlayer excitons in transition metal dichalcogenide heterostructures*. Physical Review B, **98**, 115104 $$.

https://doi.org/10.1103/PhysRevB.98.115104
