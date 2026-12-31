"""Conservative moving-slab finite volumes; temperatures and masses in SI.

No crust permeability or explicit vapor phase: boiling vapor is assumed to
escape immediately. Fixed constituent cp at 65 C (Choi–Okos), conductivity
temperature-dependent; recipe-specific diffusivity/contact are unknown.
"""

from dataclasses import dataclass

import numpy as np

from .thermal_v4 import CP, LATENT, RHO, HeatState, K, vapor_density

CP_REF = CP @ np.array([1.0, 65.0, 65.0**2])


@dataclass
class Slab:
    masses: np.ndarray
    temperature: np.ndarray
    initial_C: float
    initial_water: float
    input_J: float = 0.0
    exhaust_J: float = 0.0
    diffusivity: float = 3e-9

    @classmethod
    def create(cls, grams, catalog, mass_g, initial_C, cells=7):
        if cells < 3:
            raise ValueError("At least three cells required")
        h = HeatState.from_recipe(grams, catalog, mass_g, initial_C)
        return cls(
            np.tile(h.masses / cells, (cells, 1)),
            np.full(cells, initial_C, dtype=float),
            initial_C,
            h.initial_water_kg,
        )

    @property
    def sensible_J(self):
        return float((self.masses @ CP_REF) @ (self.temperature - self.initial_C))

    @property
    def lost_kg(self):
        return self.initial_water - float(self.masses[:, 0].sum())

    @property
    def residual_J(self):
        return self.input_J - self.exhaust_J - self.sensible_J

    def advance(self, boundary, area_cm2, height_mm, free, dt, flipped=False):
        n = len(self.temperature)
        area = area_cm2 * 1e-4
        dx = max(height_mm / 1000 / n, 1e-5)
        t = self.temperature.copy()
        m = self.masses
        c = m @ CP_REF
        energy = c * (t - self.initial_C)
        # Mixture conductivity (geometric mean of series/parallel bounds).
        v = m / RHO
        v /= v.sum(axis=1, keepdims=True)
        tc = np.clip(t, 0, 150)
        k = (K @ np.array([np.ones(n), tc, tc**2])).T
        kval = np.sqrt((v * k).sum(axis=1) / (v / k).sum(axis=1))
        face = area / dx * 2 * kval[:-1] * kval[1:] / (kval[:-1] + kval[1:])
        lower_h = boundary.air_W_m2K if boundary.oven else boundary.contact_W_m2K
        lower_T = boundary.air_C if boundary.oven else boundary.plate_C
        hs = [lower_h, boundary.air_W_m2K]
        ts = [lower_T, boundary.air_C]
        if flipped:
            hs.reverse()
            ts.reverse()
        g = area / (1 / np.array(hs) + dx / (2 * kval[[0, -1]]))
        # Backward Euler conduction, exact discrete heat flux balance.
        A = np.diag(c / dt)
        rhs = c / dt * t
        for i, f in enumerate(face):
            A[i, i] += f
            A[i + 1, i + 1] += f
            A[i, i + 1] -= f
            A[i + 1, i] -= f
        A[0, 0] += g[0]
        A[-1, -1] += g[1]
        rhs[[0, -1]] += g * ts
        t_new = np.linalg.solve(A, rhs)
        q = float(dt * np.dot(g, np.array(ts) - t_new[[0, -1]]))
        energy = c * (t_new - self.initial_C)
        self.input_J += q
        # Diffuse liquid water down its mass-per-cell gradient. Symmetric
        # transfers plus sensible enthalpy advection; explicit positivity bound.
        rate = min(0.24, self.diffusivity * dt / dx**2)
        flux = rate * (m[:-1, 0] - m[1:, 0])
        donor = np.where(flux >= 0, t_new[:-1], t_new[1:])
        ef = flux * CP_REF[0] * (donor - self.initial_C)
        m[:-1, 0] -= flux
        m[1:, 0] += flux
        energy[:-1] -= ef
        energy[1:] += ef
        # Exposed top only (paper cup or plate blocks bottom mass transfer).
        j = 0 if flipped else n - 1
        c = m @ CP_REF
        temperature = self.initial_C + energy / c
        ambient = boundary.relative_humidity * vapor_density(min(25.0, boundary.air_C))
        dm = min(
            m[j, 0],
            dt
            * area
            * boundary.air_W_m2K
            / 1206
            * max(0.0, vapor_density(temperature[j]) - ambient)
            * free
            * min(1.0, m[j, 0] / max(self.initial_water / n, 1e-20)),
        )
        hv = LATENT + CP_REF[0] * (temperature[j] - self.initial_C)
        dm = min(dm, max(energy[j], 0.0) / max(hv, 1.0))
        m[j, 0] -= dm
        energy[j] -= dm * hv
        self.exhaust_J += dm * hv
        # Local atmospheric boiling cap. Venting is immediate, not a vapor
        # diffusion model. Dry solids may exceed the liquid boiling point.
        cap = (m @ CP_REF) * (100.0 - self.initial_C)
        extra = np.minimum(m[:, 0], np.maximum(0.0, energy - cap) / LATENT)
        m[:, 0] -= extra
        e = extra * (LATENT + CP_REF[0] * (100.0 - self.initial_C))
        energy -= e
        self.exhaust_J += float(e.sum())
        self.temperature = self.initial_C + energy / (m @ CP_REF)
        if not np.isfinite(self.temperature).all() or (m < -1e-15).any():
            raise ArithmeticError("Invalid finite volume state")
