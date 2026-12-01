# Wildfire Propagation Simulator

**Semi-empirical Cellular Automaton Model for Forest Fire Spread**

**Author:** Antonio Suazo
**Contact:** antonio.suazo.work@gmail.com

---

## 1. Phenomenon & Objective

This project simulates the **spread of a surface wildfire** through a forest using a semi-empirical cellular automaton. The model predicts:
- **Fire front speed** and propagation pattern.
- **Total burned area** (ha) and number of trees affected.
- **Environmental impact**: total biomass consumed (kg) and **CO₂ emissions** (kg) based on the mass of burned wood.

It serves as a fast forecasting tool to evaluate how wind, fuel density, and radiation attenuation affect fire behaviour without needing a full CFD solver.

---

## 2. Theoretical & Mathematical Framework

**Model Type: Semi-empirical.**
The model is adapted from the heat-conservation PDE derived in *Fernández Medina (2015)*. It abstracts the complex differential equations into a **Monte Carlo cellular automaton**, where only the radiative/diffusive term is resolved locally.

The core physical principles are:
1. **Stefan-Boltzmann Law:** A burning tree emits radiation proportional to \( E = \sigma T^4 \).
2. **Beer-Lambert Attenuation:** Radiation decays geometrically and exponentially over distance \( d \): \( q(d) \propto \frac{r^2}{d^2} e^{-\alpha d} \).
3. **Calorimetry:** A receiver tree heats up according to \( \Delta T = \frac{\Delta E}{m \cdot c} \). Ignition occurs at \( 560.93 \text{ K} \).
4. **Environmental Impact:** Burned biomass (\( m_{burned} \)) and CO₂ emissions are calculated using standard IPCC factors (\( 47\% \) carbon fraction, \( \text{CO}_2/\text{C} = 3.667 \)).

**References:**
- *Base Thesis:* Fernández Medina, L.P. (2015). "Modelo matemático-numérico para simular la propagación de incendios forestales". IPICYT.
  🔗 [Full Thesis PDF (IPICYT Repository)](https://repositorio.ipicyt.edu.mx/bitstream/handle/11627/3017/TMIPICYTF4M62015.pdf?sequence=1&isAllowed=y)
- *Physics:* Stefan-Boltzmann (1884), Beer-Lambert (1852).

---

## 3. Dataset & Initial Conditions

**No external dataset is required.** The initial condition is a **synthetic forest** generated on a \( 100 \times 100 \) grid (cell size: \( 5 \text{ m} \times 5 \text{ m} \)). 
- Trees are distributed randomly with a fixed seed (`seed = 42`) for reproducibility.
- Fuel density is ~60% of the domain.
- Ignition starts at a single point, and the fire propagates based on radiative heat transfer.

---

## 4. Installation & Execution 

**Requirements:** Python ≥ 3.10 (standard library only: `csv`, `math`, `random`, `time`) *or* a C compiler (`gcc`).

### Python version:
```bash
python incendio.py
```

### C version:
```bash
gcc -O3 -o incendio incendio.c -lm
./incendio
```
## 5. Results
Graph 1: Cellular Automaton States (Fire Front vs Burn Scar)
![Result 1](mapas_estado.png)
Graph 2: Environmental Impact (Biomass & CO₂ Emissions)
![Result 2](emisiones_co2.png)


## 6. AI Disclosure
Artificial Intelligence (specifically DeepSeek) was used in this project for:

- Analyzing the original thesis PDF to extract the governing PDEs and relevant citations.

- Deriving the discretized cellular automaton rules and the C/Python numerical implementation.

- Drafting and structuring the documentation for this README.

All physical constants, calibration values, and test results were verified against the original thesis and standard literature.
