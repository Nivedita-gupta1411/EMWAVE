"""
================================================================================
RETAIL / LAB MICROWAVE ENGINEERING SUITE
Rectangular Waveguide Mode & Propagation Analyzer
================================================================================
Author: Microwave & DSA Specialist
Language: Python 3.8+ (Zero external dependencies, pure standard library)

Description:
    Analyzes electromagnetic wave propagation in an air-filled rectangular
    waveguide using custom Data Structures and Algorithms (DSA):
    - Dedicated WaveguideMode data structure
    - Custom recursive Merge Sort (O(N log N)) for cutoff frequency ordering
    - Custom Binary Search & Range Queries (O(log N)) for mode filtering
    - Degeneracy clustering algorithm with floating-point epsilon tolerance
    - Propagation characteristics (beta, vp, vg, Z) computation
    - Professional ASCII table formatter and interactive CLI
================================================================================
"""

import math
import sys
from typing import List, Optional, Tuple, Dict


# ==============================================================================
# PHYSICAL CONSTANTS (Air-Filled Waveguide: mu_r = 1, epsilon_r = 1)
# ==============================================================================
C_LIGHT: float = 3.0e8          # Speed of light in vacuum/air (m/s)
ETA_0: float = 376.73           # Characteristic impedance of free space (Ohms)
EPSILON_TOL: float = 1e-6       # Frequency tolerance for degeneracy detection (GHz)


# ==============================================================================
# 1. CORE DATA STRUCTURE
# ==============================================================================
class WaveguideMode:
    """
    Encapsulates all physical and propagation attributes of a single
    waveguide mode (TE_mn or TM_mn).
    """
    def __init__(self, mode_type: str, m: int, n: int, a_m: float, b_m: float):
        """
        Initialize mode with structural dimensions and compute cutoff frequency.

        Args:
            mode_type: "TE" or "TM"
            m: First mode index along broad dimension 'a'
            n: Second mode index along narrow dimension 'b'
            a_m: Broad dimension in meters
            b_m: Narrow dimension in meters
        """
        self.mode_type: str = mode_type.upper()
        self.m: int = m
        self.n: int = n
        self.name: str = f"{self.mode_type}{self.m}{self.n}"
        
        # Cutoff frequency calculation:
        # fc = (c / 2) * sqrt((m/a)^2 + (n/b)^2) in Hz -> convert to GHz (/ 1e9)
        spatial_factor = math.sqrt((self.m / a_m) ** 2 + (self.n / b_m) ** 2)
        self.fc_hz: float = (C_LIGHT / 2.0) * spatial_factor
        self.fc: float = self.fc_hz / 1.0e9  # in GHz
        
        # Propagation parameters at operating frequency (initialized as Evanescent)
        self.status: str = "Evanescent"
        self.beta: Optional[float] = None    # Phase constant (rad/m)
        self.vp: Optional[float] = None      # Phase velocity (m/s)
        self.vg: Optional[float] = None      # Group velocity (m/s)
        self.Z: Optional[float] = None       # Wave impedance (Ohms)

    def compute_propagation(self, f_ghz: float) -> None:
        """
        Evaluate propagation metrics at the given operating frequency f_ghz.

        Args:
            f_ghz: Operating frequency in GHz
        """
        f_hz = f_ghz * 1.0e9
        
        if f_ghz > self.fc:
            self.status = "Propagating"
            
            # Guide factor: g_factor = sqrt(1 - (fc / f)^2)
            ratio = self.fc / f_ghz
            g_factor = math.sqrt(1.0 - (ratio ** 2))
            
            # Phase constant: beta = (2 * pi * f / c) * sqrt(1 - (fc/f)^2)
            k0 = (2.0 * math.pi * f_hz) / C_LIGHT
            self.beta = k0 * g_factor
            
            # Phase velocity: vp = c / sqrt(1 - (fc/f)^2)
            self.vp = C_LIGHT / g_factor
            
            # Group velocity: vg = c * sqrt(1 - (fc/f)^2)
            self.vg = C_LIGHT * g_factor
            
            # Wave impedance: Z_TE = eta_0 / g_factor, Z_TM = eta_0 * g_factor
            if self.mode_type == "TE":
                self.Z = ETA_0 / g_factor
            else:  # TM
                self.Z = ETA_0 * g_factor
        else:
            self.status = "Evanescent"
            self.beta = None
            self.vp = None
            self.vg = None
            self.Z = None

    def __repr__(self) -> str:
        return f"<WaveguideMode {self.name} | fc={self.fc:.4f} GHz | {self.status}>"


# ==============================================================================
# 2. DSA ALGORITHMS (CUSTOM IMPLEMENTATIONS)
# ==============================================================================

def custom_merge_sort(modes: List[WaveguideMode]) -> List[WaveguideMode]:
    """
    Custom Merge Sort algorithm implemented from scratch (O(N log N) time, O(N) space).
    Sorts modes in ascending order of cutoff frequency (fc).
    Ties are broken stably by mode name.

    Args:
        modes: Dynamic list of WaveguideMode objects

    Returns:
        A new sorted list of WaveguideMode objects
    """
    if len(modes) <= 1:
        return list(modes)

    mid = len(modes) // 2
    left_half = custom_merge_sort(modes[:mid])
    right_half = custom_merge_sort(modes[mid:])

    return _merge(left_half, right_half)


def _merge(left: List[WaveguideMode], right: List[WaveguideMode]) -> List[WaveguideMode]:
    """Helper subroutine to merge two sorted mode lists."""
    merged: List[WaveguideMode] = []
    i = 0
    j = 0

    while i < len(left) and j < len(right):
        # Compare primarily by cutoff frequency fc
        diff = left[i].fc - right[j].fc
        if abs(diff) < EPSILON_TOL:
            # Secondary tie-breaker: alphabetical mode name (TE before TM, etc.)
            if left[i].name <= right[j].name:
                merged.append(left[i])
                i += 1
            else:
                merged.append(right[j])
                j += 1
        elif diff < 0:
            merged.append(left[i])
            i += 1
        else:
            merged.append(right[j])
            j += 1

    # Append remaining elements
    while i < len(left):
        merged.append(left[i])
        i += 1
    while j < len(right):
        merged.append(right[j])
        j += 1

    return merged


def binary_search_lower_bound(modes: List[WaveguideMode], target_fc: float) -> int:
    """
    Custom Binary Search finding first index where mode.fc >= target_fc.
    Time Complexity: O(log N).
    """
    low = 0
    high = len(modes)
    while low < high:
        mid = (low + high) // 2
        if modes[mid].fc < target_fc - EPSILON_TOL:
            low = mid + 1
        else:
            high = mid
    return low


def binary_search_upper_bound(modes: List[WaveguideMode], target_fc: float) -> int:
    """
    Custom Binary Search finding first index where mode.fc > target_fc.
    Time Complexity: O(log N).
    """
    low = 0
    high = len(modes)
    while low < high:
        mid = (low + high) // 2
        if modes[mid].fc <= target_fc + EPSILON_TOL:
            low = mid + 1
        else:
            high = mid
    return low


def custom_range_search(modes: List[WaveguideMode], f_low: float, f_high: float) -> List[WaveguideMode]:
    """
    Retrieve all modes with cutoff frequencies in [f_low, f_high] using
    Binary Search bounds.
    Time Complexity: O(log N + K) where K is number of matching modes.
    """
    start_idx = binary_search_lower_bound(modes, f_low)
    end_idx = binary_search_upper_bound(modes, f_high)
    return modes[start_idx:end_idx]


def custom_find_by_name(modes: List[WaveguideMode], target_name: str) -> Optional[WaveguideMode]:
    """
    Search for a mode by name (case-insensitive).
    """
    target = target_name.strip().upper()
    for mode in modes:
        if mode.name.upper() == target:
            return mode
    return None


def identify_degenerate_modes(sorted_modes: List[WaveguideMode]) -> List[List[WaveguideMode]]:
    """
    Clusters modes with identical cutoff frequencies (|fc1 - fc2| < EPSILON_TOL)
    in a single linear pass over the sorted array.
    Time Complexity: O(N), Space Complexity: O(N).

    Returns:
        List of clusters, where each cluster contains 2 or more degenerate modes.
    """
    degenerate_groups: List[List[WaveguideMode]] = []
    if not sorted_modes:
        return degenerate_groups

    n = len(sorted_modes)
    i = 0
    while i < n:
        cluster = [sorted_modes[i]]
        j = i + 1
        while j < n and abs(sorted_modes[j].fc - sorted_modes[i].fc) <= EPSILON_TOL:
            cluster.append(sorted_modes[j])
            j += 1
        
        if len(cluster) > 1:
            degenerate_groups.append(cluster)
        i = j

    return degenerate_groups


# ==============================================================================
# 3. WAVEGUIDE ANALYZER ENGINE
# ==============================================================================
class WaveguideAnalyzer:
    """
    Manages mode generation, sorting, propagation updates, and analysis queries.
    """
    def __init__(self, a_mm: float, b_mm: float, f_ghz: float, m_max: int, n_max: int):
        self.a_mm = a_mm
        self.b_mm = b_mm
        self.f_ghz = f_ghz
        self.m_max = m_max
        self.n_max = n_max
        
        # Dimensions in meters
        self.a_m = a_mm * 1.0e-3
        self.b_m = b_mm * 1.0e-3
        
        # Container for unique modes
        self.modes: List[WaveguideMode] = []
        self._generate_valid_modes()
        
        # Sort modes by cutoff frequency fc using custom Merge Sort
        self.sorted_modes: List[WaveguideMode] = custom_merge_sort(self.modes)
        
        # Compute propagation attributes at operating frequency
        self.evaluate_propagation(self.f_ghz)

    def _generate_valid_modes(self) -> None:
        """
        Part A: Valid Mode Generation
        - TE_mn: 0 <= m <= m_max, 0 <= n <= n_max, excluding TE_00
        - TM_mn: 1 <= m <= m_max, 1 <= n <= n_max (TM_m0 and TM_0n do not exist)
        """
        self.modes.clear()
        
        # Generate TE modes
        for m in range(self.m_max + 1):
            for n in range(self.n_max + 1):
                if m == 0 and n == 0:
                    continue  # TE00 does not exist in closed waveguide
                mode = WaveguideMode("TE", m, n, self.a_m, self.b_m)
                self.modes.append(mode)

        # Generate TM modes
        for m in range(1, self.m_max + 1):
            for n in range(1, self.n_max + 1):
                mode = WaveguideMode("TM", m, n, self.a_m, self.b_m)
                self.modes.append(mode)

    def evaluate_propagation(self, f_ghz: float) -> None:
        """Update propagation characteristics across all modes at frequency f_ghz."""
        self.f_ghz = f_ghz
        for mode in self.sorted_modes:
            mode.compute_propagation(f_ghz)

    @property
    def dominant_mode(self) -> Optional[WaveguideMode]:
        """The mode with the strictly lowest cutoff frequency."""
        return self.sorted_modes[0] if self.sorted_modes else None

    @property
    def top_5_modes(self) -> List[WaveguideMode]:
        """The first 5 modes in ascending order of cutoff frequency."""
        return self.sorted_modes[:5]

    @property
    def propagating_modes(self) -> List[WaveguideMode]:
        """All modes currently in propagating state (f > fc)."""
        return [m for m in self.sorted_modes if m.status == "Propagating"]

    @property
    def evanescent_modes(self) -> List[WaveguideMode]:
        """All modes currently in evanescent state (f <= fc)."""
        return [m for m in self.sorted_modes if m.status == "Evanescent"]

    def get_extreme_velocity_modes(self) -> Tuple[Optional[WaveguideMode], Optional[WaveguideMode]]:
        """
        Among propagating modes, finds:
        - Mode with maximum phase velocity (vp)
        - Mode with minimum group velocity (vg)
        """
        prop_modes = self.propagating_modes
        if not prop_modes:
            return None, None

        max_vp_mode = max(prop_modes, key=lambda m: m.vp if m.vp is not None else -1.0)
        min_vg_mode = min(prop_modes, key=lambda m: m.vg if m.vg is not None else float("inf"))
        return max_vp_mode, min_vg_mode


# ==============================================================================
# 4. PROFESSIONAL ASCII TABULAR FORMATTER
# ==============================================================================
class TableFormatter:
    """Utility class to render elegant ASCII tables with proper padding."""
    
    @staticmethod
    def print_mode_cutoff_table(modes: List[WaveguideMode], title: str = "GENERATED MODES SORTED BY CUTOFF FREQUENCY") -> None:
        print("\n" + "=" * 82)
        print(f" {title} ".center(82, "="))
        print("=" * 82)
        print(f"{'Index':<7} | {'Mode':<8} | {'Type':<6} | {'m':<4} | {'n':<4} | {'fc (GHz)':<14} | {'fc (Hz)':<22}")
        print("-" * 82)
        for idx, m in enumerate(modes, start=1):
            print(f"{idx:<7} | {m.name:<8} | {m.mode_type:<6} | {m.m:<4} | {m.n:<4} | {m.fc:<14.4f} | {m.fc_hz:<22.4e}")
        print("=" * 82)
        print(f"Total Modes Displayed: {len(modes)}\n")

    @staticmethod
    def print_propagation_table(modes: List[WaveguideMode], f_ghz: float) -> None:
        print("\n" + "=" * 105)
        print(f" COMPLETE PROPAGATION CHARACTERISTICS AT f = {f_ghz:.4f} GHz ".center(105, "="))
        print("=" * 105)
        header = (
            f"{'Mode':<8} | {'Status':<12} | {'fc (GHz)':<10} | {'f/fc':<8} | "
            f"{'beta (rad/m)':<14} | {'vp (m/s)':<14} | {'vg (m/s)':<14} | {'Z (Ohms)':<12}"
        )
        print(header)
        print("-" * 105)
        for m in modes:
            ratio_str = f"{(f_ghz / m.fc):.3f}" if m.fc > 0 else "N/A"
            if m.status == "Propagating":
                beta_str = f"{m.beta:.4f}" if m.beta is not None else "N/A"
                vp_str = f"{m.vp:.4e}" if m.vp is not None else "N/A"
                vg_str = f"{m.vg:.4e}" if m.vg is not None else "N/A"
                z_str = f"{m.Z:.4f}" if m.Z is not None else "N/A"
            else:
                beta_str = "Evanescent"
                vp_str = "N/A"
                vg_str = "N/A"
                z_str = "N/A"
            
            print(
                f"{m.name:<8} | {m.status:<12} | {m.fc:<10.4f} | {ratio_str:<8} | "
                f"{beta_str:<14} | {vp_str:<14} | {vg_str:<14} | {z_str:<12}"
            )
        print("=" * 105)

    @staticmethod
    def print_top5_and_dominant(analyzer: WaveguideAnalyzer) -> None:
        dom = analyzer.dominant_mode
        print("\n" + "*" * 60)
        print(" DOMINANT MODE & FIRST FIVE MODES SUMMARY ".center(60, "*"))
        print("*" * 60)
        if dom:
            print(f"[*] Dominant Mode : {dom.name} with fc = {dom.fc:.4f} GHz")
            print(f"    Dimensions    : a = {analyzer.a_mm:.2f} mm, b = {analyzer.b_mm:.2f} mm")
            print(f"    Status @ f={analyzer.f_ghz:.2f} GHz: {dom.status}")
        print("\nFirst 5 Modes in Ascending fc Order:")
        print(f"{'Rank':<6} | {'Mode':<8} | {'Type':<6} | {'Indices (m,n)':<15} | {'fc (GHz)':<12}")
        print("-" * 60)
        for idx, m in enumerate(analyzer.top_5_modes, start=1):
            print(f"{idx:<6} | {m.name:<8} | {m.mode_type:<6} | ({m.m}, {m.n}){'':<9} | {m.fc:<12.4f}")
        print("*" * 60 + "\n")

    @staticmethod
    def print_degeneracy_report(analyzer: WaveguideAnalyzer) -> None:
        degen_groups = identify_degenerate_modes(analyzer.sorted_modes)
        print("\n" + "=" * 70)
        print(" DEGENERATE MODES ANALYSIS ".center(70, "="))
        print("=" * 70)
        if not degen_groups:
            print("No degenerate modes found within tolerance epsilon = 1e-6 GHz.")
        else:
            print(f"Found {len(degen_groups)} degenerate group(s):")
            print(f"{'Group #':<9} | {'Degenerate Modes':<30} | {'Cutoff fc (GHz)':<16} | {'Degeneracy'}")
            print("-" * 70)
            for idx, grp in enumerate(degen_groups, start=1):
                mode_names = ", ".join(m.name for m in grp)
                fc_val = grp[0].fc
                order = f"{len(grp)}-fold"
                print(f"{idx:<9} | {mode_names:<30} | {fc_val:<16.4f} | {order}")
        print("=" * 70 + "\n")

    @staticmethod
    def print_velocity_extremes(analyzer: WaveguideAnalyzer) -> None:
        prop_count = len(analyzer.propagating_modes)
        total_count = len(analyzer.sorted_modes)
        max_vp, min_vg = analyzer.get_extreme_velocity_modes()

        print("\n" + "#" * 70)
        print(" PROPAGATING MODES & VELOCITY EXTREMES ".center(70, "#"))
        print("#" * 70)
        print(f"Operating Frequency      : {analyzer.f_ghz:.4f} GHz")
        print(f"Total Generated Modes    : {total_count}")
        print(f"Total Propagating Modes  : {prop_count}")
        print(f"Total Evanescent Modes   : {len(analyzer.evanescent_modes)}")
        print("-" * 70)
        if max_vp and min_vg:
            print(f"Highest Phase Velocity (vp) : Mode {max_vp.name}")
            print(f"  -> fc = {max_vp.fc:.4f} GHz | vp = {max_vp.vp:.4e} m/s ({max_vp.vp / C_LIGHT:.3f} c)")
            print(f"Lowest Group Velocity (vg)  : Mode {min_vg.name}")
            print(f"  -> fc = {min_vg.fc:.4f} GHz | vg = {min_vg.vg:.4e} m/s ({min_vg.vg / C_LIGHT:.3f} c)")
            
            # Theoretical verification vp * vg = c^2
            vp_vg = max_vp.vp * max_vp.vg if (max_vp.vp and max_vp.vg) else 0.0
            print(f"\nVerification of Relativistic Identity (vp * vg):")
            print(f"  For {max_vp.name}: vp * vg = {vp_vg:.6e} (m/s)^2")
            print(f"  Theoretical c^2    = {C_LIGHT**2:.6e} (m/s)^2")
            print(f"  Relative Error     = {abs(vp_vg - C_LIGHT**2) / (C_LIGHT**2):.2e}")
        else:
            print("No modes are propagating at this operating frequency!")
        print("#" * 70 + "\n")


# ==============================================================================
# 5. INTERACTIVE CLI & SEARCHING MENU
# ==============================================================================
def search_menu(analyzer: WaveguideAnalyzer) -> None:
    """Interactive CLI menu for searching and filtering modes."""
    while True:
        print("\n" + "-" * 55)
        print("         INTERACTIVE SEARCH & FILTER MENU")
        print("-" * 55)
        print(" [1] Search mode by name (e.g. TE10, TM11)")
        print(" [2] Filter modes below cutoff threshold (fc < f_target)")
        print(" [3] Filter modes in frequency range [f_low, f_high]")
        print(" [4] Display full propagation table")
        print(" [5] Display degeneracy & velocity summary")
        print(" [6] Update operating frequency (f)")
        print(" [0] Return / Exit Menu")
        print("-" * 55)
        
        choice = input("Enter your selection [0-6]: ").strip()
        
        if choice == "1":
            name = input("Enter mode name to search (e.g., TE10, TM21): ").strip()
            mode = custom_find_by_name(analyzer.sorted_modes, name)
            if mode:
                print(f"\n--> FOUND MODE DETAILS FOR '{mode.name}':")
                print(f"    Mode Type     : {mode.mode_type} (m={mode.m}, n={mode.n})")
                print(f"    Cutoff fc     : {mode.fc:.4f} GHz ({mode.fc_hz:.4e} Hz)")
                print(f"    Status @ {analyzer.f_ghz:.2f} GHz: {mode.status}")
                if mode.status == "Propagating":
                    print(f"    Phase Const \u03b2 : {mode.beta:.4f} rad/m")
                    print(f"    Phase Vel  vp : {mode.vp:.4e} m/s ({mode.vp / C_LIGHT:.4f} c)")
                    print(f"    Group Vel  vg : {mode.vg:.4e} m/s ({mode.vg / C_LIGHT:.4f} c)")
                    print(f"    Wave Impedance: {mode.Z:.4f} \u03a9")
            else:
                print(f"\n[!] Mode '{name}' was not found in generated set or does not exist physically.")

        elif choice == "2":
            try:
                f_target = float(input("Enter target cutoff threshold f_target (in GHz): "))
                # Using custom binary search lower bound for O(log N) threshold lookup
                idx = binary_search_lower_bound(analyzer.sorted_modes, f_target)
                filtered = analyzer.sorted_modes[:idx]
                TableFormatter.print_mode_cutoff_table(
                    filtered,
                    title=f"MODES WITH fc < {f_target:.4f} GHz (Total: {len(filtered)})"
                )
            except ValueError:
                print("[!] Invalid numerical input. Please enter a valid number.")

        elif choice == "3":
            try:
                f_low = float(input("Enter lower cutoff boundary f_low (in GHz): "))
                f_high = float(input("Enter upper cutoff boundary f_high (in GHz): "))
                if f_low > f_high:
                    f_low, f_high = f_high, f_low
                filtered = custom_range_search(analyzer.sorted_modes, f_low, f_high)
                TableFormatter.print_mode_cutoff_table(
                    filtered,
                    title=f"MODES WITH fc IN RANGE [{f_low:.3f}, {f_high:.3f}] GHz (Total: {len(filtered)})"
                )
            except ValueError:
                print("[!] Invalid numerical input. Please enter valid numbers.")

        elif choice == "4":
            TableFormatter.print_propagation_table(analyzer.sorted_modes, analyzer.f_ghz)

        elif choice == "5":
            TableFormatter.print_top5_and_dominant(analyzer)
            TableFormatter.print_degeneracy_report(analyzer)
            TableFormatter.print_velocity_extremes(analyzer)

        elif choice == "6":
            try:
                new_f = float(input("Enter new operating frequency f (in GHz): "))
                if new_f <= 0:
                    print("[!] Frequency must be strictly positive.")
                    continue
                analyzer.evaluate_propagation(new_f)
                print(f"[+] Successfully updated operating frequency to {new_f:.4f} GHz.")
                TableFormatter.print_propagation_table(analyzer.sorted_modes, analyzer.f_ghz)
            except ValueError:
                print("[!] Invalid input. Frequency must be a positive float.")

        elif choice == "0":
            print("Exiting search menu...")
            break
        else:
            print("[!] Invalid selection. Please choose an option from 0 to 6.")


# ==============================================================================
# 6. USER INPUT & DEMO RUNNERS
# ==============================================================================
def prompt_user_for_parameters() -> Tuple[float, float, float, int, int]:
    """Interactively prompt user for waveguide parameters with input validation."""
    print("=" * 65)
    print(" RECTANGULAR WAVEGUIDE ANALYZER: INPUT SPECIFICATIONS ")
    print("=" * 65)
    
    while True:
        try:
            a = float(input("Enter broad dimension a (in mm) [e.g. 22.86]: ").strip())
            if a <= 0:
                print("Broad dimension 'a' must be greater than 0.")
                continue
            break
        except ValueError:
            print("Please enter a valid floating-point number.")

    while True:
        try:
            b = float(input("Enter narrow dimension b (in mm) [e.g. 10.16]: ").strip())
            if b <= 0:
                print("Narrow dimension 'b' must be greater than 0.")
                continue
            break
        except ValueError:
            print("Please enter a valid floating-point number.")

    while True:
        try:
            f = float(input("Enter operating frequency f (in GHz) [e.g. 10.0]: ").strip())
            if f <= 0:
                print("Operating frequency 'f' must be greater than 0.")
                continue
            break
        except ValueError:
            print("Please enter a valid floating-point number.")

    while True:
        try:
            m_max = int(input("Enter maximum mode index m_max [e.g. 3]: ").strip())
            if m_max < 0:
                print("m_max must be >= 0.")
                continue
            break
        except ValueError:
            print("Please enter a valid non-negative integer.")

    while True:
        try:
            n_max = int(input("Enter maximum mode index n_max [e.g. 3]: ").strip())
            if n_max < 0:
                print("n_max must be >= 0.")
                continue
            break
        except ValueError:
            print("Please enter a valid non-negative integer.")

    return a, b, f, m_max, n_max


def run_analysis(a: float, b: float, f: float, m_max: int, n_max: int, interactive: bool = True) -> WaveguideAnalyzer:
    """Executes the full pipeline and prints all reports."""
    print(f"\n[+] Initializing Waveguide: a={a:.2f} mm, b={b:.2f} mm, f={f:.2f} GHz, m_max={m_max}, n_max={n_max}")
    analyzer = WaveguideAnalyzer(a, b, f, m_max, n_max)

    # 1. Sorted modes cutoff table
    TableFormatter.print_mode_cutoff_table(analyzer.sorted_modes)

    # 2. Dominant mode and Top 5 modes
    TableFormatter.print_top5_and_dominant(analyzer)

    # 3. Degeneracy analysis
    TableFormatter.print_degeneracy_report(analyzer)

    # 4. Complete propagation table
    TableFormatter.print_propagation_table(analyzer.sorted_modes, f)

    # 5. Velocity extremes & summary
    TableFormatter.print_velocity_extremes(analyzer)

    # 6. Interactive search menu if requested
    if interactive:
        search_menu(analyzer)

    return analyzer


def run_standard_demos():
    """Runs standard automated test benchmarks (WR-90 and WR-62)."""
    print("\n" + "#" * 80)
    print(" DEMO RUN 1: STANDARD WR-90 WAVEGUIDE (X-BAND) ".center(80, "#"))
    print("#" * 80)
    # WR-90: a = 22.86 mm, b = 10.16 mm, f = 10 GHz, m_max = 3, n_max = 3
    run_analysis(a=22.86, b=10.16, f=10.0, m_max=3, n_max=3, interactive=False)

    print("\n" + "#" * 80)
    print(" DEMO RUN 2: STANDARD WR-62 WAVEGUIDE (Ku-BAND) ".center(80, "#"))
    print("#" * 80)
    # WR-62: a = 15.80 mm, b = 7.90 mm, f = 15 GHz, m_max = 3, n_max = 3
    run_analysis(a=15.80, b=7.90, f=15.0, m_max=3, n_max=3, interactive=False)


# ==============================================================================
# MAIN ENTRY POINT
# ==============================================================================
if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "--demo":
        run_standard_demos()
    else:
        print("\nWelcome to the Rectangular Waveguide Propagation & DSA Suite.")
        print("Choose an option:")
        print("  [1] Run Interactive Waveguide Analysis (custom inputs)")
        print("  [2] Run Automated Lab Benchmarks (WR-90 and WR-62 test runs)")
        choice = input("Enter choice [1/2]: ").strip()
        if choice == "2":
            run_standard_demos()
        else:
            a, b, f, m_max, n_max = prompt_user_for_parameters()
            run_analysis(a, b, f, m_max, n_max, interactive=True)
