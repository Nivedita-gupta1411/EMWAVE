# Microwave Engineering Lab Report: Rectangular Waveguide Propagation & DSA Analysis

**Course:** ECT 307 (Microwave Engineering)  
**Program:** B.Tech (ECE), Semester – V  
**Topic:** Propagation Characteristics Analysis of Air-Filled Rectangular Waveguides using Data Structures & Algorithms  

---

## 1. Executive Summary & Objective

In microwave transmission systems, rectangular hollow waveguides are quintessential guiding structures operating as high-pass spatial filters. Unlike TEM transmission lines (such as coaxial cables or microstrip lines) which support wave propagation down to DC ($f = 0$), hollow waveguides support **TE** (Transverse Electric, $E_z = 0, H_z \ne 0$) and **TM** (Transverse Magnetic, $H_z = 0, E_z \ne 0$) modes, each exhibiting a characteristic cutoff frequency $f_c$.

The objective of this project is to develop an industrial-grade, modular, and optimized computational engine in Python that:
1. Dynamically generates all physically valid $TE_{mn}$ and $TM_{mn}$ mode records without duplicates.
2. Implements a custom **Divide-and-Conquer Merge Sort** algorithm ($O(N \log N)$) to sort and rank modes by cutoff frequency without relying on built-in library sorting.
3. Classifies mode status (**Propagating** vs. **Evanescent**) and computes critical electromagnetic propagation metrics: phase constant ($\beta$), phase velocity ($v_p$), group velocity ($v_g$), and mode wave impedance ($Z_{TE}, Z_{TM}$).
4. Employs binary search lower- and upper-bound routines ($O(\log N)$) to provide interactive frequency threshold and range queries.
5. Identifies mode degeneracy and verifies fundamental relativistic and wave mechanics principles (such as $v_p \cdot v_g = c^2$).

---

## 2. Theoretical Formulation & Physics Foundations

### 2.1 Waveguide Geometry and Coordinate System
Consider an air-filled rectangular metallic pipe aligned along the $z$-axis with cross-sectional dimensions:
- Broad dimension: $a$ (along the $x$-axis, where $x \in [0, a]$)
- Narrow dimension: $b$ (along the $y$-axis, where $y \in [0, b]$), typically $a > b$ (standard aspect ratio $a/b = 2$).
- Dielectric properties: Free space / air ($\epsilon_r = 1.0, \mu_r = 1.0$).
- Intrinsic impedance of free space: $\eta_0 = \sqrt{\frac{\mu_0}{\epsilon_0}} \approx 376.73\ \Omega$ (or $120\pi\ \Omega$).
- Speed of light: $c = \frac{1}{\sqrt{\mu_0 \epsilon_0}} = 3.0 \times 10^8\text{ m/s}$.

### 2.2 Boundary Conditions & Mode Existence
From Maxwell's equations and Helmholtz's wave equations subject to perfect electric conductor (PEC) boundary conditions ($\mathbf{E}_{\text{tangential}} = 0$ on metallic walls):

1. **Transverse Electric ($TE_{mn}$) Modes:**
   $$H_z(x, y, z) = H_0 \cos\left(\frac{m\pi x}{a}\right) \cos\left(\frac{n\pi y}{b}\right) e^{-j\beta z}$$
   - Indices: $m = 0, 1, 2, \dots$ and $n = 0, 1, 2, \dots$
   - **Exclusion:** $m = 0$ and $n = 0$ simultaneously yields a spatially constant $H_z$ with identically zero transverse fields ($\mathbf{E}_t = \mathbf{0}, \mathbf{H}_t = \mathbf{0}$). Thus, $TE_{00}$ does not exist.

2. **Transverse Magnetic ($TM_{mn}$) Modes:**
   $$E_z(x, y, z) = E_0 \sin\left(\frac{m\pi x}{a}\right) \sin\left(\frac{n\pi y}{b}\right) e^{-j\beta z}$$
   - Indices: $m = 1, 2, 3, \dots$ and $n = 1, 2, 3, \dots$
   - **Exclusion:** If either $m = 0$ or $n = 0$, $\sin(0) = 0$, causing $E_z$ and all associated transverse field components to vanish identically. Hence, $TM_{m0}$ and $TM_{0n}$ modes cannot exist.

### 2.3 Cutoff Frequency Formula
The cutoff frequency $f_c$ (in GHz) for any $(m, n)$ mode is:
$$f_c = \frac{c}{2 \times 10^9} \sqrt{\left(\frac{m}{a}\right)^2 + \left(\frac{n}{b}\right)^2}$$
where $a, b$ are converted to meters.

The **Dominant Mode** is the mode possessing the lowest cutoff frequency. For standard waveguides where $a > b$, this is unconditionally the $TE_{10}$ mode:
$$f_{c, TE_{10}} = \frac{c}{2a}$$

### 2.4 Propagation Metrics (At Operating Frequency $f$)
The guide factor / dispersion factor is defined as:
$$g = \sqrt{1 - \left(\frac{f_c}{f}\right)^2}$$

- **Condition 1: $f > f_c$ (Propagating State)**
  The wave vector along the guide is purely real, allowing unattenuated energy transmission:
  - **Phase Constant ($\beta$):**
    $$\beta = k_0 \sqrt{1 - \left(\frac{f_c}{f}\right)^2} = \frac{2\pi f \times 10^9}{c} \sqrt{1 - \left(\frac{f_c}{f}\right)^2}\quad [\text{rad/m}]$$
  - **Phase Velocity ($v_p$):** Rate at which surfaces of constant phase propagate:
    $$v_p = \frac{\omega}{\beta} = \frac{c}{\sqrt{1 - \left(\frac{f_c}{f}\right)^2}} > c\quad [\text{m/s}]$$
  - **Group Velocity ($v_g$):** Rate at which electromagnetic energy and information travel:
    $$v_g = \frac{d\omega}{d\beta} = c \sqrt{1 - \left(\frac{f_c}{f}\right)^2} < c\quad [\text{m/s}]$$
  - **Fundamental Velocity Invariant:**
    $$v_p \cdot v_g = c^2$$
  - **Wave Impedance ($Z$):**
    $$Z_{TE} = \frac{\eta_0}{\sqrt{1 - \left(\frac{f_c}{f}\right)^2}} > \eta_0\quad [\Omega]$$
    $$Z_{TM} = \eta_0 \sqrt{1 - \left(\frac{f_c}{f}\right)^2} < \eta_0\quad [\Omega]$$

- **Condition 2: $f \le f_c$ (Evanescent / Cutoff State)**
  $$\beta \to 0, \quad \gamma = \alpha + j\beta = \alpha$$
  The field decays exponentially along $z$ without transferring real time-averaged power. In this state, $v_p$, $v_g$, and real characteristic wave impedance are physically non-transmitting (represented as `Evanescent` / `N/A`).

---

## 3. Step-by-Step Algorithm & Pseudocode

```
Algorithm: Rectangular Waveguide Mode Analysis & Propagation Engine
Inputs: 
    a_mm   : Broad dimension (mm)
    b_mm   : Narrow dimension (mm)
    f_ghz  : Operating frequency (GHz)
    m_max  : Upper bound of mode index m (integer >= 0)
    n_max  : Upper bound of mode index n (integer >= 0)
Outputs:
    Sorted mode directory, dominant mode, first 5 modes,
    degeneracy clusters, propagation parameter tables, and filtered query results.
```

### 3.1 Pseudocode

```python
Class WaveguideMode:
    Fields:
        mode_type: String ("TE" or "TM")
        m, n: Integers
        name: String (e.g., "TE10")
        fc: Float (GHz)
        fc_hz: Float (Hz)
        status: String ("Propagating" or "Evanescent")
        beta, vp, vg, Z: Optional Floats

    Function Init(mode_type, m, n, a_m, b_m):
        this.mode_type = mode_type
        this.m = m
        this.n = n
        this.name = mode_type + str(m) + str(n)
        this.fc_hz = (c / 2.0) * sqrt((m / a_m)^2 + (n / b_m)^2)
        this.fc = this.fc_hz / 1e9
        this.status = "Evanescent"
        this.beta = None, this.vp = None, this.vg = None, this.Z = None

    Function ComputePropagation(f_ghz):
        if f_ghz > this.fc:
            this.status = "Propagating"
            ratio = this.fc / f_ghz
            g = sqrt(1.0 - ratio^2)
            k0 = (2 * pi * f_ghz * 1e9) / c
            this.beta = k0 * g
            this.vp = c / g
            this.vg = c * g
            if this.mode_type == "TE":
                this.Z = eta_0 / g
            else:
                this.Z = eta_0 * g
        else:
            this.status = "Evanescent"
            this.beta = None, this.vp = None, this.vg = None, this.Z = None


Function GenerateModes(m_max, n_max, a_m, b_m):
    modes = Empty List
    # Generate TE modes
    For m from 0 to m_max:
        For n from 0 to n_max:
            if m == 0 and n == 0:
                continue # Strictly exclude TE00
            modes.Append(New WaveguideMode("TE", m, n, a_m, b_m))
            
    # Generate TM modes
    For m from 1 to m_max:
        For n from 1 to n_max:
            modes.Append(New WaveguideMode("TM", m, n, a_m, b_m))
            
    Return modes


Function CustomMergeSort(modes):
    if length(modes) <= 1:
        Return modes
    mid = length(modes) // 2
    left = CustomMergeSort(modes[0 : mid])
    right = CustomMergeSort(modes[mid : end])
    Return Merge(left, right)

Function Merge(left, right):
    result = Empty List
    i = 0, j = 0
    While i < length(left) and j < length(right):
        diff = left[i].fc - right[j].fc
        if abs(diff) < 1e-6:
            # Deterministic stable tie-breaking: TE before TM
            if left[i].name <= right[j].name:
                result.Append(left[i]); i += 1
            else:
                result.Append(right[j]); j += 1
        elif diff < 0:
            result.Append(left[i]); i += 1
        else:
            result.Append(right[j]); j += 1
    Append remaining elements from left and right to result
    Return result


Function IdentifyDegenerateModes(sorted_modes):
    degenerate_groups = Empty List
    i = 0
    While i < length(sorted_modes):
        cluster = [sorted_modes[i]]
        j = i + 1
        While j < length(sorted_modes) and abs(sorted_modes[j].fc - sorted_modes[i].fc) <= 1e-6:
            cluster.Append(sorted_modes[j])
            j += 1
        if length(cluster) > 1:
            degenerate_groups.Append(cluster)
        i = j
    Return degenerate_groups


Function BinarySearchLowerBound(modes, target_fc):
    low = 0, high = length(modes)
    While low < high:
        mid = (low + high) // 2
        if modes[mid].fc < target_fc - 1e-6:
            low = mid + 1
        else:
            high = mid
    Return low

Function BinarySearchUpperBound(modes, target_fc):
    low = 0, high = length(modes)
    While low < high:
        mid = (low + high) // 2
        if modes[mid].fc <= target_fc + 1e-6:
            low = mid + 1
        else:
            high = mid
    Return low

Function RangeSearch(modes, f_low, f_high):
    start_idx = BinarySearchLowerBound(modes, f_low)
    end_idx = BinarySearchUpperBound(modes, f_high)
    Return modes[start_idx : end_idx]
```

---

## 4. Time and Space Complexity Analysis

Let $M = m_{max} + 1$ and $N = n_{max} + 1$.  
Total modes generated:
$$K = [(M \times N) - 1] + [(M - 1) \times (N - 1)] = 2MN - M - N$$
For $m_{max} = 3, n_{max} = 3 \implies M = 4, N = 4 \implies K = 2(16) - 4 - 4 = 24$ modes.

| Algorithmic Subroutine | Data Structure Used | Time Complexity | Auxiliary Space Complexity | Justification & Optimality |
| :--- | :--- | :--- | :--- | :--- |
| **Valid Mode Generation** | Contiguous Dynamic Array (`list`) | $\mathcal{O}(m_{max} \cdot n_{max})$ | $\mathcal{O}(K)$ | Direct bounded nested enumeration. Zero redundant passes or duplicates. |
| **Custom Cutoff Sorting** | Custom Merge Sort | $\mathcal{O}(K \log K)$ | $\mathcal{O}(K)$ | **Guaranteed worst-case $\mathcal{O}(K \log K)$** and **Strictly Stable**. QuickSort risks $\mathcal{O}(K^2)$ worst-case on already sorted or highly degenerate arrays. |
| **Degeneracy Detection** | Sliding Window Two-Pointer Scan | $\mathcal{O}(K)$ | $\mathcal{O}(K)$ | Operates directly on the sorted array in a single linear pass. |
| **Frequency Threshold Search ($f_c < f_{target}$)** | Binary Search (`LowerBound`) | $\mathcal{O}(\log K)$ | $\mathcal{O}(1)$ | Explores monotonicity of the sorted cutoff frequencies to find partition index in logarithmic time. |
| **Frequency Range Search ($[f_{low}, f_{high}]$)** | Binary Search Range Slicing | $\mathcal{O}(\log K + P)$ | $\mathcal{O}(P)$ output | Logarithmic index bounding followed by contiguous slice retrieval of $P$ matching modes. |
| **Mode Name Lookup** | Linear / Hash lookup | $\mathcal{O}(K)$ | $\mathcal{O}(1)$ | Exact string match across mode array. |

---

## 5. Sample Test Runs & Comparative Verification

### 5.1 Test Configuration 1: Standard WR-90 Waveguide (X-Band)
- **Parameters:** $a = 22.86\text{ mm}$, $b = 10.16\text{ mm}$, $f = 10.0\text{ GHz}$, $m_{max} = 3$, $n_{max} = 3$.
- **Aspect Ratio:** $a/b = 2.25$.

#### 1. Dominant Mode & First 5 Modes:
- **Dominant Mode:** $TE_{10}$ with $f_c = 6.5617\text{ GHz}$ (Propagating).
- **First 5 Modes in Order of Cutoff:**
  1. $TE_{10}$: $f_c = 6.5617\text{ GHz}$
  2. $TE_{20}$: $f_c = 13.1234\text{ GHz}$
  3. $TE_{01}$: $f_c = 14.7638\text{ GHz}$
  4. $TE_{11}$: $f_c = 16.1563\text{ GHz}$
  5. $TM_{11}$: $f_c = 16.1563\text{ GHz}$

#### 2. Degeneracy Analysis:
- Total degenerate groups detected: **9 groups** (each is a 2-fold degenerate pair consisting of $TE_{mn}$ and $TM_{mn}$ where $m \ge 1, n \ge 1$):
  - $\{TE_{11}, TM_{11}\}$ at $16.1563\text{ GHz}$
  - $\{TE_{21}, TM_{21}\}$ at $19.7533\text{ GHz}$
  - $\{TE_{31}, TM_{31}\}$ at $24.6063\text{ GHz}$
  - $\{TE_{12}, TM_{12}\}$ at $30.2478\text{ GHz}$
  - $\{TE_{22}, TM_{22}\}$ at $32.3125\text{ GHz}$
  - $\{TE_{32}, TM_{32}\}$ at $35.4877\text{ GHz}$
  - $\{TE_{13}, TM_{13}\}$ at $44.7748\text{ GHz}$
  - $\{TE_{23}, TM_{23}\}$ at $46.1946\text{ GHz}$
  - $\{TE_{33}, TM_{33}\}$ at $48.4688\text{ GHz}$

#### 3. Propagation Characteristics at Operating Frequency $f = 10.0\text{ GHz}$:
- Total Generated Modes: 24
- **Propagating Modes:** Exactly **1 mode** ($TE_{10}$)
- **Evanescent Modes:** 23 modes ($f < f_c$)
- **Parameters for $TE_{10}$:**
  - $f_c = 6.5617\text{ GHz}$
  - $f / f_c = 1.524$
  - Dispersion factor $g = \sqrt{1 - (6.5617/10.0)^2} = 0.7546$
  - $\beta = 158.0537\text{ rad/m}$
  - $v_p = 3.9755 \times 10^8\text{ m/s}$ ($1.325\ c$)
  - $v_g = 2.2639 \times 10^8\text{ m/s}$ ($0.755\ c$)
  - $Z_{TE} = 499.2319\ \Omega$
  - Product $v_p \cdot v_g = (3.9755 \times 10^8) \times (2.2639 \times 10^8) = 9.0000 \times 10^{16}\text{ (m/s)}^2 = c^2$

---

### 5.2 Test Configuration 2: Standard WR-62 Waveguide (Ku-Band)
- **Parameters:** $a = 15.80\text{ mm}$, $b = 7.90\text{ mm}$, $f = 15.0\text{ GHz}$, $m_{max} = 3$, $n_{max} = 3$.
- **Aspect Ratio:** $a/b = 2.0$ (exact integer ratio).

#### 1. Dominant Mode & First 5 Modes:
- **Dominant Mode:** $TE_{10}$ with $f_c = 9.4937\text{ GHz}$ (Propagating).
- **First 5 Modes in Order of Cutoff:**
  1. $TE_{10}$: $f_c = 9.4937\text{ GHz}$
  2. $TE_{01}$: $f_c = 18.9873\text{ GHz}$
  3. $TE_{20}$: $f_c = 18.9873\text{ GHz}$
  4. $TE_{11}$: $f_c = 21.2285\text{ GHz}$
  5. $TM_{11}$: $f_c = 21.2285\text{ GHz}$

#### 2. Enhanced Degeneracy Analysis (Due to $a = 2b$ Aspect Ratio):
In WR-62 where $a = 2b$:
$$f_c(m, n) = \frac{c}{2} \sqrt{\left(\frac{m}{2b}\right)^2 + \left(\frac{n}{b}\right)^2} = \frac{c}{4b} \sqrt{m^2 + 4n^2}$$
Notice that for $(m=0, n=1)$ and $(m=2, n=0)$:
$$f_c(TE_{01}) = \frac{c}{4b}\sqrt{0 + 4(1)^2} = \frac{c}{2b}$$
$$f_c(TE_{20}) = \frac{c}{4b}\sqrt{2^2 + 0} = \frac{c}{2b}$$
Both modes have identical cutoff frequency ($18.9873\text{ GHz}$).
The algorithm automatically identifies:
- Group 1: $\{TE_{01}, TE_{20}\}$ at $18.9873\text{ GHz}$ (Cross-mode geometrical degeneracy)
- Group 2: $\{TE_{11}, TM_{11}\}$ at $21.2285\text{ GHz}$
- Group 3: $\{TE_{21}, TM_{21}\}$ at $26.8522\text{ GHz}$
- Group 4: $\{TE_{31}, TM_{31}\}$ at $34.2299\text{ GHz}$
- Group 5: $\{TE_{12}, TM_{12}\}$ at $39.1434\text{ GHz}$
- Group 6: $\{TE_{22}, TM_{22}\}$ at $42.4570\text{ GHz}$
- Group 7: $\{TE_{32}, TM_{32}\}$ at $47.4684\text{ GHz}$
- Group 8: $\{TE_{13}, TM_{13}\}$ at $57.7477\text{ GHz}$
- Group 9: $\{TE_{23}, TM_{23}\}$ at $60.0432\text{ GHz}$
- Group 10: $\{TE_{33}, TM_{33}\}$ at $63.6855\text{ GHz}$

#### 3. Propagation Characteristics at Operating Frequency $f = 15.0\text{ GHz}$:
- Total Generated Modes: 24
- **Propagating Modes:** Exactly **1 mode** ($TE_{10}$)
- **Parameters for $TE_{10}$:**
  - $f_c = 9.4937\text{ GHz}$
  - $f / f_c = 1.580$
  - Dispersion factor $g = \sqrt{1 - (9.4937/15.0)^2} = 0.7742$
  - $\beta = 243.2297\text{ rad/m}$
  - $v_p = 3.8748 \times 10^8\text{ m/s}$ ($1.292\ c$)
  - $v_g = 2.3227 \times 10^8\text{ m/s}$ ($0.774\ c$)
  - $Z_{TE} = 486.5903\ \Omega$
  - Product $v_p \cdot v_g = 9.0000 \times 10^{16}\text{ (m/s)}^2 = c^2$

---

## 6. Technical Observations & Engineering Discussion

### 6.1 Wave Dispersion and Wave Velocities ($v_p > c$ vs. $v_g < c$)
- **Apparent Superluminal Phase Velocity ($v_p > c$):**  
  As calculated, for WR-90 at $10\text{ GHz}$, $v_p = 1.325\ c$. This does not violate Einstein's theory of Special Relativity. The phase velocity represents the speed at which points of equal geometric phase sweep along the metallic waveguide boundary as plane waves reflect back and forth at an angle $\theta$:
  $$v_p = \frac{c}{\sin\theta} > c$$
  No physical matter, energy, or signal is transmitted at $v_p$.
- **Subluminal Energy/Signal Transport ($v_g < c$):**  
  The actual information packet and electromagnetic energy propagate at the group velocity:
  $$v_g = c \sin\theta < c$$
  At $f \to f_c^+$, $g \to 0$, meaning $v_g \to 0$ (the waves reflect perpendicularly between side walls without progressing down the guide) and $v_p \to \infty$.
- **Invariance Relationship:**  
  The analytical verification confirms:
  $$v_p \cdot v_g = \left(\frac{c}{\sqrt{1 - (f_c/f)^2}}\right) \cdot \left(c \sqrt{1 - (f_c/f)^2}\right) = c^2$$
  This directly mirrors the relativistic relation between de Broglie phase velocity and particle velocity in quantum mechanics.

### 6.2 Mode Degeneracy: Rectangular vs. Square Waveguides
- **Standard Rectangular Waveguide ($a \ne b, a \ne 2b$):**  
  Degeneracy is purely **polarization/mode-type degeneracy** between $TE_{mn}$ and $TM_{mn}$ for $m \ge 1, n \ge 1$. Their cutoff frequencies match because both depend on the same spatial eigenvalues:
  $$k_c^2 = \left(\frac{m\pi}{a}\right)^2 + \left(\frac{n\pi}{b}\right)^2$$
- **Integer Aspect Ratio ($a = 2b$ as in WR-62):**  
  Additional geometrical cross-mode degeneracy emerges, specifically $TE_{01}$ and $TE_{20}$, because $(0)^2 + 4(1)^2 = (2)^2 + 4(0)^2 = 4$.
- **Square Waveguide ($a = b$):**  
  In a square waveguide, cross-index degeneracy is pervasive: $f_c(TE_{mn}) = f_c(TE_{nm}) = f_c(TM_{mn}) = f_c(TM_{nm})$. For example, $TE_{10}$ and $TE_{01}$ have identical cutoff frequencies, eliminating the dominant single-mode operating window.

### 6.3 Single-Mode Operating Bandwidth
In microwave systems, waveguides are intentionally operated strictly in the **single-mode regime** (only the dominant $TE_{10}$ mode can propagate) to prevent **modal dispersion** and cross-mode signal distortion.
- For WR-90:
  - $f_{c, TE_{10}} = 6.562\text{ GHz}$
  - Next higher mode cutoff: $f_{c, TE_{20}} = 13.123\text{ GHz}$
  - Theoretical single-mode bandwidth: $6.562\text{ GHz} \le f < 13.123\text{ GHz}$ (a $2:1$ frequency ratio).
  - Recommended practical operating bandwidth: $8.2\text{ GHz} - 12.4\text{ GHz}$ (standard X-band), leaving safety margins against cutoff attenuation near $f_c$ and higher-order excitation near $2f_c$.
