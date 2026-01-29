# VLE Flash Calculation using Peng-Robinson EOS

## Overview
This MATLAB project performs isothermal **Vapor-Liquid Equilibrium (VLE)** flash calculations for multicomponent hydrocarbon mixtures. It implements the **Peng-Robinson Equation of State (EOS)** to determine the thermodynamic properties and phase compositions of the mixture at a specified pressure and temperature.

The algorithm follows a rigorous iterative procedure involving the **Rachford-Rice equation** and **fugacity coefficient** updates to ensure thermodynamic equilibrium.

## 🚀 Features
* **Equation of State:** Peng-Robinson cubic equation of state for accurate phase behavior prediction.
* **Initialization:** Uses **Wilson's Correlation** for initial K-value estimates.
* **Flash Algorithm:** Implements the **Newton-Raphson method** to solve the Rachford-Rice objective function.
* **Phase Identification:** Automatically distinguishes between liquid and vapor roots for the compressibility factor ($Z$).
* **Convergence:** Strict convergence criteria based on fugacity equality ($\epsilon \le 10^{-14}$).

## 📂 Project Structure
The repository is organized as a MATLAB Project:

```text
VLE_Flash_Calculation/
│
├── main_flash.m              # Main execution script
├── input_data.m              # User inputs (T, P, Compositions, Critical Props)
│
├── +correlations/            # Correlations Package
│   ├── wilson_k.m            # Wilson's correlation for initial K
│   └── plus_fraction.m       # Plus fraction property estimations
│
├── +flash/                   # Flash Calculations Package
│   ├── rachford_rice.m       # Newton-Raphson solver for vapor fraction (nv)
│   └── update_compositions.m # Calculation of xi and yi
│
├── +eos/                     # Equation of State Package
│   ├── mixing_rules.m        # Mixing rules for 'a' and 'b' parameters
│   ├── solve_cubic_Z.m       # Cubic equation solver for Z (Liquid/Vapor)
│   └── fugacity_coeff.m      # Fugacity coefficient calculation
│
└── README.md                 # Project Documentation

```

## 🧮 Mathematical Model

### 1. Initialization

Initial equilibrium ratios () are estimated using **Wilson's Correlation**:
$$ K_i = \frac{P_{ci}}{P} \exp \left[ 5.37(1+\omega_i) \left( 1 - \frac{T_{ci}}{T} \right) \right] $$

### 2. Vapor Fraction ()

The code solves the **Rachford-Rice equation** using the Newton-Raphson method to find the vapor fraction ():
$$ f(n_v) = \sum_{i=1}^{n} \frac{z_i(K_i-1)}{n_v(K_i-1)+1} = 0 $$

### 3. Peng-Robinson EOS

The compressibility factor () is calculated by solving the cubic equation:
$$ Z^3 + (B-1)Z^2 + (A-3B^2-2B)Z - (AB-B^2-B^3) = 0 $$
Where  and  are dimensionless parameters derived from mixing rules.

### 4. Thermodynamic Equilibrium

The loop continues until the fugacity of each component in the liquid phase equals that in the vapor phase:
$$ \hat{f}_i^L = \hat{f}_i^V \quad \Rightarrow \quad x_i \phi_i^L = y_i \phi_i^V $$
K-values are updated using Successive Substitution:
$$ K_i^{new} = \frac{\phi_i^L}{\phi_i^V} $$
Convergence criterion: Equality of component fugacities.

## 💻 Usage

1. Clone the repository.
2. Open `input_data.m` and define your mixture components, critical properties (), system Temperature (), and Pressure ().
3. Run `main_flash.m` in MATLAB.
4. Results (Liquid/Vapor composition, Densities, Z-factors) will be displayed in the Command Window.

## 📋 Input Requirements

* **Pressure:** psia
* **Temperature:** Rankine
* **Composition:** Mole fractions ()
* **Properties:** Critical Temperature, Critical Pressure, Acentric Factor, Molecular Weight.

## 🤝 Contribution

Feel free to fork this project to add support for other Equations of State (e.g., SRK) or binary interaction parameters ().

## 👤 Author

**Amin** *Chemical Engineering | Python & MATLAB Developer*
