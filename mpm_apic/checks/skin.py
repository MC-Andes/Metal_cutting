"""Traza el borde visible a partir de la concentración de partículas."""

import numpy as np
from PIL import Image
from scipy.ndimage import gaussian_filter, gaussian_filter1d


def sat(x):
    return np.clip(x, 0, 1)


def smooth(x):
    a = sat(x)
    return a * a * (3 - 2 * a)


def mix(a, b, c):
    return a + (b - a) * c[..., None]


def rgb(a):
    return np.array(a, dtype=np.float32)


class Surface:
    def __init__(self, bounds, w, h, R, dp):
        self.w = w
        self.h = h
        self.R = R
        self.dp = dp
        self.left, self.bottom, length, height = bounds
        self.step = length / w
        self.x = (np.arange(w, dtype=np.float32)[None, :] + 0.5) * self.step + self.left
        self.y = (h - np.arange(h, dtype=np.float32)[:, None] - 0.5) * self.step + self.bottom
        self.top = height + self.bottom
        self.sigma = dp / self.step
        # Mantener fija la luz en todas las imágenes.
        self.bg = rgb([228, 235, 240]) + rgb([22, 19, 15]) * (0.2 + 0.8 * sat(self.y / height))[..., None]
        gen = np.random.default_rng(402)
        noise = gen.standard_normal((h, w), dtype=np.float32)
        self.brush = gaussian_filter1d(noise, 6, axis=1) * 6
        self.toolgrain = gaussian_filter1d(noise, 2, axis=0) * 2
        self.base = rgb([124, 147, 164]) + rgb([58, 51, 41]) * sat(self.y / 620.0)[..., None]
        self.base = self.base + (self.brush + 5 * np.cos(self.y / 85.0))[..., None]

    def field(self, p):
        # El borde se dibuja donde la ocupación llega a la mitad. El suavizado
        # abarca una separación de puntos y solo afecta al dibujo.
        x = (p["x"] - self.left) / self.step - 0.5
        y = (self.top - p["y"]) / self.step - 0.5
        j = x.astype(int)
        i = y.astype(int)
        if j.min() < 0 or i.min() < 0 or j.max() >= self.w - 1 or i.max() >= self.h - 1:
            raise ValueError("clipped material")
        a = x - j
        b = y - i
        area = self.sigma**2 * p["J"]
        v = np.zeros((2, self.h, self.w), dtype=np.float32)
        # La textura se mueve con el metal.
        tint = 6 * np.sin(p["Y"] * 0.167) + 4 * np.sin(p["X"] * 0.125 + 0.17 * p["Y"])
        for dy, wy in enumerate((1 - b, b)):
            for dx, wx in enumerate((1 - a, a)):
                q = area * wx * wy
                np.add.at(v[0], (i + dy, j + dx), q)
                np.add.at(v[1], (i + dy, j + dx), q * tint)
        gaussian_filter(v, (0, self.sigma, self.sigma), mode="constant", output=v)
        return v[0], v[1] / np.maximum(0.1, v[0])

    def render(self, p, u):
        density, tint = self.field(p)
        normal = (density - 0.5) * (2.507 * self.sigma)
        dy, dx = np.gradient(normal)
        rim = np.exp(-np.maximum(0, normal) * 0.75)
        light = np.clip(70 * dy + 31 * dx, -72, 70)
        color = self.base + (tint + rim * (light - 24))[..., None]
        edge = smooth(normal + 0.5)
        # Una distancia positiva indica que el punto está fuera de la herramienta.
        R = self.R
        x = self.x - u + R
        y = self.y - 500 - R
        s = np.sin(np.deg2rad(7))
        c = np.cos(np.deg2rad(7))
        arc = (y < 0) & (x * c - s * y >= 0)
        g = np.where(arc, np.hypot(x, y), np.maximum(x, -s * x - c * y)) - R
        z = -g / self.step
        shadow = gaussian_filter(edge, 3)
        bg = self.bg * (1 - 0.13 * np.roll(shadow, (3, 2), axis=(0, 1)))[..., None]
        surface = mix(bg, color, edge)
        surface *= 1 - (0.19 * np.exp(-np.maximum(g, 0) / 14))[..., None]
        # Las bandas de luz quedan dentro de la herramienta.
        tool = (
            rgb([44, 53, 65])
            + (self.toolgrain + 14 * sat(self.y / 1500) + 15 * np.exp(-(((x + 240.0) / 340) ** 2)))[
                ..., None
            ]
        )
        margin = -g
        gold = (
            rgb([193, 137, 56])
            + (48 * sat(1 - abs(margin - 10) / 7) + 15 * sat(x / 30) + self.toolgrain)[..., None]
        )
        tool = mix(tool, gold, smooth((0.52 * R - margin) / self.step + 0.5))
        tool += (
            42 * np.exp(-(((margin - R * 0.55) / self.step) ** 2)) - 63 * sat(1 - margin / (2 * self.step))
        )[..., None]
        img = mix(surface, tool, smooth(z + 0.5))
        return Image.fromarray(np.uint8(np.clip(img, 0, 255)))
