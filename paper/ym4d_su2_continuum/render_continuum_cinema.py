"""
RTX 4080 CUDA + NVENC 1080p 3D Cinematic Visual Feast Renderer
4D Pure SU(2) Yang-Mills Continuum Limit (1920x1080 @ 30fps, 60s = 1800 frames)
GPU volumetric point/filament splatter + 2-tier CUDA Gaussian bloom + ACES Filmic
tone mapping + GPU-synthesized stereo score + NVIDIA h264_nvenc hardware encoding.
"""
import os
import math
import time
import wave
import subprocess
import numpy as np
import torch
import torch.nn.functional as F
from PIL import Image, ImageDraw, ImageFont

# === AGENTS.md §7 Memory & Time Guard ===
W, H = 1920, 1080
FPS = 30
DURATION = 60.0
N_FRAMES = int(FPS * DURATION)  # 1800 frames

peak_bytes = (W * H * 4 * 12) + int(44100 * DURATION * 2 * 4)
assert peak_bytes < 3e9, f"PEAK TOO LARGE: {peak_bytes}"
print("EST PEAK: %.2f GB (CPU host) | GPU: RTX 4080 CUDA + NVENC" % (peak_bytes / 1e9), flush=True)

t0_wall = time.time()
def guard():
    el = time.time() - t0_wall
    if el > 210:
        print("TIME GUARD: aborting at %.0fs" % el, flush=True)
        raise SystemExit(3)

assert torch.cuda.is_available(), "CUDA GPU not available!"
DEV = torch.device("cuda:0")
print("ACTIVE GPU:", torch.cuda.get_device_name(0), flush=True)

OUT_DIR = r"d:\Dev\math\paper\ym4d_su2_continuum"
OUT_MP4 = os.path.join(OUT_DIR, "continuum_limit_3d_feast.mp4")
TMP_WAV = r"C:\Users\hooya\.gemini\antigravity\brain\65fc2987-58b5-4471-bb5e-eb0770abcae0\scratch\continuum_score_gpu.wav"
os.makedirs(os.path.dirname(TMP_WAV), exist_ok=True)

# === Fonts ===
FONT_CN_BOLD = r"C:\Windows\Fonts\msyhbd.ttc"
FONT_CN_REG = r"C:\Windows\Fonts\msyh.ttc"
FONT_SERIF_ITAL = r"C:\Windows\Fonts\georgiai.ttf"
FONT_MONO = r"C:\Windows\Fonts\consola.ttf"
FONT_MATH = r"C:\Windows\Fonts\cambria.ttc"

def load_font(path, size):
    try:
        return ImageFont.truetype(path, size)
    except Exception:
        return ImageFont.load_default()

f_cn_big = load_font(FONT_CN_BOLD, 50)
f_cn_act = load_font(FONT_CN_BOLD, 34)
f_cn_sub = load_font(FONT_CN_REG, 22)
f_mono_sm = load_font(FONT_MONO, 19)
f_mono_md = load_font(FONT_MONO, 22)
f_quote = load_font(FONT_SERIF_ITAL, 40)
f_math_lg = load_font(FONT_MATH, 32)
f_math_md = load_font(FONT_MATH, 27)

def clamp(x, a=0.0, b=1.0):
    return a if x < a else (b if x > b else x)

def smoothstep(x):
    x = clamp(x, 0.0, 1.0)
    return x * x * (3.0 - 2.0 * x)

def fade_window(t, t_start, t_end, fi=0.85, fo=0.85):
    if t < t_start or t > t_end:
        return 0.0
    return min(smoothstep((t - t_start) / fi), smoothstep((t_end - t) / fo))

# === 1. GPU-Synthesized Stereo Cosmic Orchestral Score (60s @ 44.1 kHz) ===
@torch.no_grad()
def generate_score_gpu(path, duration=60.0, sr=44100):
    ts = time.time()
    n = int(duration * sr)
    t = torch.linspace(0.0, duration, n, device=DEV, dtype=torch.float32)
    L = torch.zeros(n, device=DEV, dtype=torch.float32)
    R = torch.zeros(n, device=DEV, dtype=torch.float32)
    two_pi = 2.0 * math.pi

    chords = [
        (0.0,  9.5,  [73.42, 146.83, 220.00, 261.63, 349.23, 440.00]),
        (9.0,  19.5, [58.27, 116.54, 174.61, 220.00, 293.66, 349.23]),
        (19.0, 29.5, [87.31, 174.61, 220.00, 261.63, 329.63, 392.00]),
        (29.0, 40.5, [65.41, 130.81, 196.00, 293.66, 329.63, 392.00]),
        (40.0, 50.5, [98.00, 146.83, 233.08, 293.66, 349.23, 440.00]),
        (50.0, 60.0, [73.42, 146.83, 220.00, 293.66, 369.99, 440.00, 554.37]),
    ]
    for c_idx, (t0, t1, freqs) in enumerate(chords):
        i0, i1 = max(0, int(t0 * sr)), min(n, int(t1 * sr))
        tl = t[i0:i1] - t0
        dur = t1 - t0
        env = torch.clamp(tl / 1.8, 0.0, 1.0) * torch.clamp((dur - tl) / 1.8, 0.0, 1.0)
        env = env * env * (3.0 - 2.0 * env)
        shimmer = 0.86 + 0.14 * torch.sin(two_pi * 0.24 * tl + c_idx)
        pad_l = torch.zeros_like(tl)
        pad_r = torch.zeros_like(tl)
        for k, f in enumerate(freqs):
            det = 1.0 + (0.0022 if k % 2 == 0 else -0.0020)
            w = 0.21 if k == 0 else (0.115 / (1.0 + 0.14 * k))
            s1 = torch.sin(two_pi * f * tl) + 0.22 * torch.sin(two_pi * 2.0 * f * tl)
            s2 = torch.sin(two_pi * f * det * tl + 0.4 * k) + 0.18 * torch.sin(two_pi * 2.0 * f * det * tl)
            pan = 0.35 + 0.30 * (k / max(1, len(freqs) - 1))
            pad_l += w * (s1 * (1.0 - pan) + s2 * pan)
            pad_r += w * (s2 * (1.0 - pan) + s1 * pan)
        L[i0:i1] += pad_l * env * shimmer
        R[i0:i1] += pad_r * env * shimmer

    chimes = [
        (0.4, 587.33, 0.17), (4.5, 880.00, 0.11),
        (9.2, 698.46, 0.17), (14.2, 587.33, 0.11),
        (19.2, 659.25, 0.17), (24.2, 783.99, 0.11),
        (29.2, 783.99, 0.19), (34.6, 1046.50, 0.13),
        (40.2, 880.00, 0.18), (45.2, 698.46, 0.12),
        (50.2, 739.99, 0.21), (52.6, 880.00, 0.17), (55.0, 1174.66, 0.20),
    ]
    for tc, fc, amp in chimes:
        i0 = int(tc * sr)
        i1 = min(n, i0 + int(3.8 * sr))
        tl = t[i0:i1] - tc
        c_env = torch.exp(-tl * 1.15) * torch.clamp(tl / 0.025, 0.0, 1.0)
        bell = torch.sin(two_pi * fc * tl) + 0.35 * torch.sin(two_pi * 2.0 * fc * tl) * torch.exp(-tl * 2.0)
        L[i0:i1] += amp * bell * c_env * 0.9
        R[i0:i1] += amp * bell * c_env * 1.1

    master_env = torch.clamp(t / 1.5, 0.0, 1.0) * torch.clamp((duration - t) / 2.8, 0.0, 1.0)
    L = torch.tanh(L * master_env * 1.18) * 0.80
    R = torch.tanh(R * master_env * 1.18) * 0.80
    stereo = torch.stack([L, R], dim=-1).mul(32767.0).clamp(-32767, 32767).to(torch.int16).cpu().numpy()

    with wave.open(path, "wb") as wf:
        wf.setnchannels(2)
        wf.setsampwidth(2)
        wf.setframerate(sr)
        wf.writeframes(stereo.tobytes())
    print(f"GPU Score synthesized in {time.time() - ts:.2f}s", flush=True)

generate_score_gpu(TMP_WAV, DURATION)

# === 2. Pre-render 1080p Overlay Cards Once (Uploaded as RGBA Tensors to RTX 4080) ===
def pil_rgba_to_gpu(img):
    arr = np.asarray(img, dtype=np.float32) / 255.0
    rgb = torch.from_numpy(arr[:, :, :3]).permute(2, 0, 1).contiguous().to(DEV)
    alp = torch.from_numpy(arr[:, :, 3:4]).permute(2, 0, 1).contiguous().to(DEV)
    return rgb, alp

def make_scene_overlay(title_cn, sub_en, eq1, eq2, eq_color, border_rgba, tag_right):
    img = Image.new("RGBA", (W, H), (0, 0, 0, 0))
    d = ImageDraw.Draw(img)
    # Top-left title
    d.text((52, 34), title_cn, fill=(248, 244, 236, 255), font=f_cn_act)
    d.text((52, 82), sub_en, fill=(154, 182, 224, 240), font=f_cn_sub)
    # Top-right badge
    tw = d.textlength(tag_right, font=f_mono_sm)
    d.rounded_rectangle([W - tw - 76, 36, W - 44, 76], radius=10,
                        fill=(8, 15, 32, 200), outline=(88, 165, 240, 165), width=2)
    d.text((W - tw - 60, 46), tag_right, fill=(132, 244, 232, 255), font=f_mono_sm)
    # Bottom-center glass formula card
    w1 = d.textlength(eq1, font=f_math_lg)
    w2 = d.textlength(eq2, font=f_math_md)
    bw = int(max(w1, w2)) + 84
    bh = 114
    bx = (W - bw) // 2
    by = H - bh - 44
    d.rounded_rectangle([bx, by, bx + bw, by + bh], radius=18,
                        fill=(6, 12, 26, 212), outline=border_rgba, width=2)
    d.text((bx + (bw - w1) / 2, by + 16), eq1, fill=eq_color + (255,), font=f_math_lg)
    d.text((bx + (bw - w2) / 2, by + 64), eq2, fill=(178, 212, 246, 245), font=f_math_md)
    return pil_rgba_to_gpu(img)

def make_opening_card():
    img = Image.new("RGBA", (W, H), (4, 8, 18, 165))
    d = ImageDraw.Draw(img)
    t1 = "FOUR-DIMENSIONAL PURE SU(2) YANG–MILLS THEORY"
    t2 = "四维纯 SU(2) 杨–米尔斯连续极限 · 3D 视觉盛宴"
    t3 = "Yuxuan Jiang & Gemini 4 Neon   ·   CMP CIMP-S-26-03210   ·   doi:10.5281/zenodo.24845350"
    d.text(((W - d.textlength(t1, font=f_mono_md)) / 2, H * 0.36), t1, fill=(244, 190, 94, 255), font=f_mono_md)
    d.text(((W - d.textlength(t2, font=f_cn_big)) / 2, H * 0.43), t2, fill=(252, 249, 242, 255), font=f_cn_big)
    d.text(((W - d.textlength(t3, font=f_mono_sm)) / 2, H * 0.54), t3, fill=(138, 236, 228, 255), font=f_mono_sm)
    return pil_rgba_to_gpu(img)

def make_closing_card():
    img = Image.new("RGBA", (W, H), (4, 8, 18, 195))
    d = ImageDraw.Draw(img)
    m1 = "FOUR-DIMENSIONAL PURE SU(2) YANG–MILLS CONTINUUM LIMIT"
    m2 = "“The Grand Line continues onward; from this point forth, the future has arrived.”"
    m3 = "伟大航路仍然继续，至此，未来已至"
    m4 = "Jointly Researched & Proved by Human and Artificial Intelligence · Yuxuan Jiang & Gemini 4 Neon"
    m5 = "CMP: CIMP-S-26-03210   ·   Zenodo DOI: 10.5281/zenodo.24845350   ·   22/22 Lean 4 Theorems (0 sorrys)"
    d.text(((W - d.textlength(m1, font=f_mono_md)) / 2, H * 0.30), m1, fill=(138, 236, 228, 255), font=f_mono_md)
    d.text(((W - d.textlength(m2, font=f_quote)) / 2, H * 0.39), m2, fill=(252, 214, 128, 255), font=f_quote)
    d.text(((W - d.textlength(m3, font=f_cn_big)) / 2, H * 0.49), m3, fill=(255, 251, 242, 255), font=f_cn_big)
    d.text(((W - d.textlength(m4, font=f_mono_sm)) / 2, H * 0.62), m4, fill=(174, 194, 228, 255), font=f_mono_sm)
    d.text(((W - d.textlength(m5, font=f_mono_sm)) / 2, H * 0.68), m5, fill=(92, 240, 174, 255), font=f_mono_sm)
    return pil_rgba_to_gpu(img)

print("Uploading 1080p typography & formula overlays to RTX 4080 VRAM...", flush=True)
OPEN_OV = make_opening_card()
CLOSE_OV = make_closing_card()
SCENE_OVS = [
    make_scene_overlay(
        "序章 · 两圈渐近自由轨迹与热力学优先极限",
        "4D Pure SU(2) Wilson Lattice Torus  ·  Thermodynamic-First Limit",
        "a(β) = Λ⁻¹ exp(−γ* β) β⁵¹/¹²¹,      γ* = 3π²/11 ≈ 2.69171",
        "lim (a ↓ 0) ∘ lim (L → ∞)      ·      c₋ ≤ bᴷ a(β) Λ ≤ c₊",
        (222, 243, 255), (88, 180, 255, 190), "ACT I · 4D TESSERACT T_L^4"
    ),
    make_scene_overlay(
        "定理 I · SU(2) = S³ 测地块支配与全局高斯支配 (GD1)",
        "Hopf Fibration Geodesics  ·  Minimal Internal Landau Gauge (Zero Boundary Jacobian)",
        "∑ |Ã(Lan)|² ≤ (π²/4) C_b β_k S_W(U),      det J(∂S_lg) ≡ 1",
        "⇒    E[ exp(λ Φ_a(f)) ] ≤ exp( C_GD(R) λ² ‖f‖²_{H⁻¹} )    (∀λ ∈ ℝ)",
        (255, 242, 206), (244, 190, 94, 195), "ACT II · SU(2) HOPF + GD1"
    ),
    make_scene_overlay(
        "定理 II-III · Weyl 紧性、时间反射正性 (OS2) 与双对象识别",
        "4D Weyl Shells  ·  Euclidean Mirror Plane t = 0  ·  Gauge-Fixing Independence (I8-d/e)",
        "⟨ (Θ F) · F ⟩ ≥ 0   (OS2),        S_n(G₁) ≡ S_n(G₂)   (I8-e)",
        "lim sup E[ |W_r(Γ_r; U) − W_r^cov(Φ)|² ] ≤ C(Γ_r)(β(r)⁻²⁺⁴ᵉ + exp(C₁ − c β(r)²ᵉ)) → 0",
        (214, 255, 236), (66, 230, 156, 195), "ACT III · OS2 MIRROR & I8-d/e"
    ),
    make_scene_overlay(
        "定理 IV · 全连续 O(4) 旋转不变性恢复 (OS3)",
        "Hypercubic H4 Crystal Melting Under b^-2 Contraction & Luscher Gradient Flow",
        "‖E_aniso(k+1)‖ ≤ C_dim b⁻² ‖E_aniso(k)‖ + C₆ β_k⁻ᶯ,      ∂_t B_t = D_t* F_t",
        "⇒    S_n(f ∘ R) = S_n(f)      for all R ∈ O(4)      (Full Continuum Symmetry)",
        (226, 245, 255), (77, 230, 217, 195), "ACT IV · H4 -> O(4) SPHERE"
    ),
    make_scene_overlay(
        "定理 V · 16-平移半立方棋盘抵消与无条件非平凡性 (NT / SW)",
        "Exact Volume Cancellation (L_c^4 -> 1)  ·  0++ Two-Gluon Spatial Dipole Excitation",
        "P(Bad B₀(R)) ≤ 16(2R+1)⁴ exp(C₁ − c_lf β₀²ᵉ)      (16-Shift Chessboard)",
        "⇒    m_phys(β, L) ≤ C_NT a(β),        H_cont ≠ ℂ Ω      (Unconditional NT)",
        (255, 234, 188), (244, 190, 94, 195), "ACT V · 16-SHIFT CHESSBOARD"
    ),
    make_scene_overlay(
        "推论与终幕 · 双侧质量隙传递与 22 条 Lean 4 认证",
        "Osterwalder-Schrader Reconstruction  ·  22/22 Lean 4 Theorems (0 sorrys)",
        "0 < c₂ ≤ m_phys(cont) ≤ C_NT < ∞        (Two-Sided Continuum Transfer)",
        "spec(H_cont) ⊂ {0} ∪ [c₂, ∞),        spec(H_cont) ∩ [c₂, C_NT] ≠ ∅",
        (216, 255, 236), (66, 230, 156, 200), "ACT VI · SPECTRUM & LEAN 4"
    ),
]

# === 3. GPU Backdrop, Starfield, & Separable Bloom Kernels ===
yy = torch.linspace(-1.0, 1.0, H, device=DEV)
xx = torch.linspace(-1.0, 1.0, W, device=DEV)
gy, gx = torch.meshgrid(yy, xx, indexing="ij")
r2 = gx * gx + gy * gy
BG_GPU = torch.stack([
    0.005 + 0.022 * torch.exp(-r2 * 1.9) + 0.020 * torch.exp(-((gx - 0.55) ** 2 + (gy + 0.42) ** 2) * 3.4),
    0.009 + 0.030 * torch.exp(-r2 * 1.7) + 0.018 * torch.exp(-((gx + 0.50) ** 2 + (gy - 0.35) ** 2) * 2.8),
    0.022 + 0.062 * torch.exp(-r2 * 1.5) + 0.032 * torch.exp(-((gx + 0.35) ** 2 + (gy + 0.28) ** 2) * 2.5),
], dim=0).contiguous()  # Deep obsidian velvet space for high-contrast HDR neon bloom!

# Separable 1D Gaussian kernels for fast GPU 2-tier volumetric bloom
def make_gauss_1d(radius, sigma):
    x = torch.arange(-radius, radius + 1, device=DEV, dtype=torch.float32)
    k = torch.exp(-0.5 * (x / sigma) ** 2)
    k = k / k.sum()
    return k.view(1, 1, 1, -1).repeat(3, 1, 1, 1), k.view(1, 1, -1, 1).repeat(3, 1, 1, 1)

KH1, KV1 = make_gauss_1d(9, 3.8)
KH2, KV2 = make_gauss_1d(15, 6.8)

@torch.no_grad()
def apply_bloom_and_tonemap(hdr):
    # hdr: (3, H, W)
    b1 = F.avg_pool2d(hdr.unsqueeze(0), 2)
    b1 = F.conv2d(b1, KH1, padding=(0, 9), groups=3)
    b1 = F.conv2d(b1, KV1, padding=(9, 0), groups=3)
    b2 = F.avg_pool2d(b1, 2)
    b2 = F.conv2d(b2, KH2, padding=(0, 15), groups=3)
    b2 = F.conv2d(b2, KV2, padding=(15, 0), groups=3)
    up1 = F.interpolate(b1, size=(H, W), mode="bilinear", align_corners=False)[0]
    up2 = F.interpolate(b2, size=(H, W), mode="bilinear", align_corners=False)[0]
    x = hdr * 1.55 + 1.45 * up1 + 1.85 * up2
    # ACES Filmic Tone Mapping for vivid cinema HDR glow & velvet dark contrast
    x = (x * (2.51 * x + 0.03)) / (x * (2.43 * x + 0.59) + 0.14)
    return torch.clamp(x, 0.0, 1.0)

# === 4. Ultra-Fast Vectorized GPU 3D Point & Filament Splatter ===
@torch.no_grad()
def rot_y_gpu(pts, a):
    c, s = math.cos(a), math.sin(a)
    x = pts[:, 0] * c + pts[:, 2] * s
    z = -pts[:, 0] * s + pts[:, 2] * c
    return torch.stack([x, pts[:, 1], z], dim=-1)

@torch.no_grad()
def rot_x_gpu(pts, a):
    c, s = math.cos(a), math.sin(a)
    y = pts[:, 1] * c - pts[:, 2] * s
    z = pts[:, 1] * s + pts[:, 2] * c
    return torch.stack([pts[:, 0], y, z], dim=-1)

@torch.no_grad()
def sample_segments_gpu(p0, p1, cols, samples=48):
    # p0, p1: (M, 3), cols: (M, 3) -> dense 3D filament points (M*samples, 3)
    u = torch.linspace(0.0, 1.0, samples, device=DEV).view(1, samples, 1)
    pts = (p0.unsqueeze(1) * (1.0 - u) + p1.unsqueeze(1) * u).reshape(-1, 3)
    c = cols.unsqueeze(1).expand(-1, samples, -1).reshape(-1, 3)
    return pts, c

@torch.no_grad()
def splat_3d_gpu(hdr, pts, cols, cam_z=5.4, fov=980.0, cy_ratio=0.47, spread=1):
    # pts: (N, 3), cols: (N, 3)
    z = cam_z - pts[:, 2]
    mask = z > 0.45
    pts = pts[mask]
    cols = cols[mask]
    z = z[mask]
    scale = fov / z
    sx = (W * 0.5) + pts[:, 0] * scale
    sy = (H * cy_ratio) - pts[:, 1] * scale
    depth_fade = torch.clamp((cam_z + 2.4 - z) / 4.2, 0.18, 1.35).unsqueeze(-1)
    cols = cols * depth_fade

    ix = sx.to(torch.int64)
    iy = sy.to(torch.int64)
    valid = (ix >= 2) & (ix < W - 2) & (iy >= 2) & (iy < H - 2)
    ix, iy, cols = ix[valid], iy[valid], cols[valid]
    flat = hdr.view(3, -1)
    if spread == 0:
        # 5-pixel luminous core even for dense clouds so every fiber pops in 1080p!
        for dx, dy, wgt in [(0, 0, 1.35), (1, 0, 0.52), (-1, 0, 0.52), (0, 1, 0.52), (0, -1, 0.52)]:
            idx = (iy + dy) * W + (ix + dx)
            flat.index_add_(1, idx, (cols * wgt).t())
    else:
        # 9-pixel rich glowing neon filament core
        for dx, dy, wgt in [(0, 0, 1.8), (1, 0, 0.85), (-1, 0, 0.85), (0, 1, 0.85), (0, -1, 0.85),
                            (1, 1, 0.42), (-1, 1, 0.42), (1, -1, 0.42), (-1, -1, 0.42)]:
            idx = (iy + dy) * W + (ix + dx)
            flat.index_add_(1, idx, (cols * wgt).t())

# === 5. Precomputed GPU Static Geometries ===
# Starfield (260 stars)
torch.manual_seed(2026)
STARS_X = torch.randint(4, W - 4, (260,), device=DEV)
STARS_Y = torch.randint(4, H - 4, (260,), device=DEV)
STARS_P = torch.rand(260, device=DEV) * (2.0 * math.pi)
STARS_COL = torch.where(
    (torch.rand(260, 1, device=DEV) > 0.72),
    torch.tensor([[1.0, 0.80, 0.44]], device=DEV),
    torch.tensor([[0.64, 0.84, 1.0]], device=DEV)
)

# 1) 4D Tesseract edges
TESS_V = torch.tensor([[x, y, z, w4]
                       for x in (-1.0, 1.0) for y in (-1.0, 1.0)
                       for z in (-1.0, 1.0) for w4 in (-1.0, 1.0)], device=DEV, dtype=torch.float32)
TESS_EI = torch.tensor([i for i in range(16) for j in range(i + 1, 16)
                        if (TESS_V[i] - TESS_V[j]).abs().gt(0.5).sum().item() == 1], device=DEV)
TESS_EJ = torch.tensor([j for i in range(16) for j in range(i + 1, 16)
                        if (TESS_V[i] - TESS_V[j]).abs().gt(0.5).sum().item() == 1], device=DEV)

# 2) SU(2) ≅ S^3 Dense Hopf Fibration (4 nested tori, 56 Villarceau circles -> 26,880 glowing 3D points!)
hopf_pts_list, hopf_col_list = [], []
hopf_palette = [
    [0.24, 0.68, 1.05],
    [0.24, 0.92, 0.88],
    [0.98, 0.74, 0.30],
    [0.28, 0.94, 0.64],
]
for tidx, eta in enumerate([0.36, 0.65, 0.94, 1.20]):
    nfib = 11 + tidx * 3
    xi1 = torch.linspace(0.0, 2.0 * math.pi, 180, device=DEV)
    s_e, c_e = math.sin(eta), math.cos(eta)
    for k in range(nfib):
        xi2 = 2.0 * math.pi * k / nfib + tidx * 0.27
        x1 = torch.cos(xi1 + xi2) * s_e
        x2 = torch.sin(xi1 + xi2) * s_e
        x3 = torch.cos(xi1 - xi2) * c_e
        x4 = torch.sin(xi1 - xi2) * c_e
        denom = torch.clamp(1.0 - 0.72 * x4, min=0.26)
        p = torch.stack([x1 / denom, x2 / denom, x3 / denom], dim=-1) * 1.18
        c = torch.tensor(hopf_palette[tidx], device=DEV).view(1, 3).expand_as(p) * 0.42
        hopf_pts_list.append(p)
        hopf_col_list.append(c)
HOPF_PTS = torch.cat(hopf_pts_list, dim=0)
HOPF_COL = torch.cat(hopf_col_list, dim=0)

# Unit Cube Edges
CUBE_V = torch.tensor([[x, y, z] for x in (-0.5, 0.5) for y in (-0.5, 0.5) for z in (-0.5, 0.5)], device=DEV, dtype=torch.float32)
CUBE_EI = torch.tensor([i for i in range(8) for j in range(i + 1, 8)
                        if (CUBE_V[i] - CUBE_V[j]).abs().gt(0.2).sum().item() == 1], device=DEV)
CUBE_EJ = torch.tensor([j for i in range(8) for j in range(i + 1, 8)
                        if (CUBE_V[i] - CUBE_V[j]).abs().gt(0.2).sum().item() == 1], device=DEV)

# 3) Dense 3D O(4) Sphere / H_4 Crystal Surface (32,000 points + meridian rings)
th_s = torch.linspace(0.05, math.pi - 0.05, 160, device=DEV)
ph_s = torch.linspace(0.0, 2.0 * math.pi, 200, device=DEV)
TH, PH = torch.meshgrid(th_s, ph_s, indexing="ij")
SNX = (torch.sin(TH) * torch.cos(PH)).reshape(-1)
SNY = torch.cos(TH).reshape(-1)
SNZ = (torch.sin(TH) * torch.sin(PH)).reshape(-1)
SH4 = (SNX ** 4 + SNY ** 4 + SNZ ** 4) - 0.60
# Highlight crisp latitude/longitude wireframe lines inside the dense cloud
WIRE_MASK = ((torch.arange(160, device=DEV).view(-1, 1) % 10 == 0) |
             (torch.arange(200, device=DEV).view(1, -1) % 10 == 0)).reshape(-1).float().unsqueeze(-1)

# 4) 3D Weyl Spectral Nebula (6,000 random unit vectors on S^2 for Act 3)
weyl_dir = torch.randn(4500, 3, device=DEV)
weyl_dir = weyl_dir / weyl_dir.norm(dim=-1, keepdim=True)
weyl_rad = torch.rand(4500, 1, device=DEV) * 1.9 + 0.35

# === 6. Six GPU Scene Renderers ===
@torch.no_grad()
def render_act1_gpu(t, hdr):
    loc = t / 9.0
    a_xw, a_yz, a_xy = t * 0.65, t * 0.42, t * 0.28
    c1, s1 = math.cos(a_xw), math.sin(a_xw)
    c2, s2 = math.cos(a_yz), math.sin(a_yz)

    for sc, col_a, col_b, n_samp in [
        (1.18, [0.32, 0.72, 1.15], [0.98, 0.76, 0.32], 84),
        (0.62 + 0.14 * math.sin(t * 1.15), [0.25, 0.94, 0.86], [0.26, 0.94, 0.62], 64),
        (0.32 + 0.06 * math.cos(t * 1.7), [0.98, 0.78, 0.34], [0.40, 0.82, 1.10], 42),
    ]:
        v = TESS_V * sc
        x = v[:, 0] * c1 - v[:, 3] * s1
        w4 = v[:, 0] * s1 + v[:, 3] * c1
        y = v[:, 1] * c2 - v[:, 2] * s2
        z = v[:, 1] * s2 + v[:, 2] * c2
        d4 = 3.15 - 0.82 * w4
        p3 = torch.stack([x / d4, y / d4, z / d4], dim=-1) * 2.85
        p3 = rot_x_gpu(rot_y_gpu(p3, a_xy), 0.30)

        p0, p1 = p3[TESS_EI], p3[TESS_EJ]
        ca = torch.tensor(col_a, device=DEV).view(1, 3)
        cb = torch.tensor(col_b, device=DEV).view(1, 3)
        edge_cols = ca * (0.65 + 0.35 * torch.linspace(0, 1, len(TESS_EI), device=DEV).view(-1, 1)) + cb * 0.25
        pts, cols = sample_segments_gpu(p0, p1, edge_cols * 0.55, samples=n_samp)
        splat_3d_gpu(hdr, pts, cols, cam_z=5.6, fov=1020.0)

        # Streaming golden gauge quanta beads along every 4D edge
        u = ((t * 0.85 + torch.arange(len(TESS_EI), device=DEV) * 0.13) % 1.0).view(-1, 1)
        beads = p0 * (1.0 - u) + p1 * u
        bcol = torch.tensor([[1.8, 1.45, 0.75]], device=DEV).expand(len(beads), 3)
        splat_3d_gpu(hdr, beads, bcol, cam_z=5.6, fov=1020.0, spread=1)
        # Vertices
        vcol = torch.tensor([[1.6, 1.9, 2.2]], device=DEV).expand(16, 3)
        splat_3d_gpu(hdr, p3, vcol, cam_z=5.6, fov=1020.0, spread=1)

@torch.no_grad()
def render_act2_gpu(t, hdr):
    loc = (t - 9.0) / 10.0
    morph = smoothstep((loc - 0.48) / 0.30)
    ay = t * 0.55
    ax = 0.42 + 0.22 * math.sin(t * 0.48)

    # 1) Dense glowing SU(2) ≅ S^3 Hopf Fibration
    hp = rot_x_gpu(rot_y_gpu(HOPF_PTS * (1.02 - 0.25 * morph), ay), ax)
    splat_3d_gpu(hdr, hp, HOPF_COL * (1.0 - 0.55 * morph), cam_z=5.2, fov=960.0, spread=0)

    # 2) Minimal Internal Landau b-Blocks + Blazing Emerald Zero-Jacobian Interface Plane
    if morph > 0.02:
        by = 0.45 + 0.35 * math.sin(t * 0.6)
        bx = 0.30
        for side, col in [(-0.82, [0.34, 0.76, 1.25]), (0.82, [1.22, 0.42, 0.56])]:
            cv = CUBE_V * 1.52
            cv[:, 0] += side
            cv = rot_x_gpu(rot_y_gpu(cv, by), bx)
            pts, cols = sample_segments_gpu(cv[CUBE_EI], cv[CUBE_EJ],
                                            torch.tensor(col, device=DEV).view(1, 3).expand(12, 3) * (0.95 * morph),
                                            samples=85)
            splat_3d_gpu(hdr, pts, cols, cam_z=5.4, fov=1020.0)

        # Glowing emerald Zero-Jacobian seam sheet at x = 0
        gy_p, gz_p = torch.meshgrid(torch.linspace(-0.98, 0.98, 36, device=DEV),
                                    torch.linspace(-0.98, 0.98, 36, device=DEV), indexing="ij")
        sheet = torch.stack([torch.zeros_like(gy_p), gy_p, gz_p], dim=-1).reshape(-1, 3)
        sheet = rot_x_gpu(rot_y_gpu(sheet, by), bx)
        scol = torch.tensor([[0.28, 1.35, 0.85]], device=DEV).expand(len(sheet), 3) * (0.55 * morph)
        splat_3d_gpu(hdr, sheet, scol, cam_z=5.4, fov=1020.0, spread=0)

@torch.no_grad()
def render_act3_gpu(t, hdr):
    loc = (t - 19.0) / 10.0
    ay = 0.42 * math.sin(t * 0.48) + 0.36
    ax = 0.40

    # Early Weyl spectral tightening cloud (first 3.5s) fading into OS2 mirror
    weyl_a = 1.0 - smoothstep((loc - 0.18) / 0.25)
    if weyl_a > 0.02:
        shrink = 1.0 - 0.42 * smoothstep(loc / 0.35)
        wp = rot_x_gpu(rot_y_gpu(weyl_dir * (weyl_rad * shrink), t * 0.45), 0.35)
        wc = torch.tensor([[0.28, 0.92, 0.86]], device=DEV).expand(len(wp), 3) * (0.45 * weyl_a)
        splat_3d_gpu(hdr, wp, wc, cam_z=5.6, fov=1000.0, spread=0)

    # Shimmering golden t = 0 Euclidean Reflection Hyperplane
    mirror_a = smoothstep((loc - 0.08) / 0.20)
    if mirror_a > 0.02:
        span = 2.5
        lines_p0, lines_p1, lines_c = [], [], []
        for g in range(-8, 9):
            u = g / 8.0 * span
            col = [1.35, 1.02, 0.42] if g == 0 else [0.55, 0.42, 0.18]
            lines_p0.append([u, 0.0, -span]); lines_p1.append([u, 0.0, span]); lines_c.append(col)
            lines_p0.append([-span, 0.0, u]); lines_p1.append([span, 0.0, u]); lines_c.append(col)
        p0 = rot_x_gpu(rot_y_gpu(torch.tensor(lines_p0, device=DEV), ay), ax)
        p1 = rot_x_gpu(rot_y_gpu(torch.tensor(lines_p1, device=DEV), ay), ax)
        lc = torch.tensor(lines_c, device=DEV) * (0.65 * mirror_a)
        pts, cols = sample_segments_gpu(p0, p1, lc, samples=70)
        splat_3d_gpu(hdr, pts, cols, cam_z=5.6, fov=1020.0, spread=0)

        # Swirling gauge-orbit vectors Φ_a(x) (rotate rapidly under g(x) ∈ SU(2))
        g_ang = t * 3.1
        vp0, vp1 = [], []
        for ix in (-1.6, -0.8, 0.0, 0.8, 1.6):
            for iz in (-1.2, 0.0, 1.2):
                for iy in (-0.95, 0.95):
                    ang = g_ang + ix * 1.2 + iz * 0.9
                    vp0.append([ix, iy, iz])
                    vp1.append([ix + 0.30 * math.cos(ang), iy + 0.18 * math.sin(ang * 1.3), iz + 0.30 * math.sin(ang)])
        vp0 = rot_x_gpu(rot_y_gpu(torch.tensor(vp0, device=DEV), ay), ax)
        vp1 = rot_x_gpu(rot_y_gpu(torch.tensor(vp1, device=DEV), ay), ax)
        vpts, vcols = sample_segments_gpu(vp0, vp1, torch.tensor([[0.36, 0.62, 1.05]], device=DEV).expand(len(vp0), 3) * (0.55 * mirror_a), samples=18)
        splat_3d_gpu(hdr, vpts, vcols, cam_z=5.6, fov=1020.0, spread=0)

        # Twin Smeared 3D Wilson Loops W_r (t > 0, emerald) & ΘW_r (t < 0, sapphire)
        r_smear = 0.24 - 0.16 * smoothstep(loc)
        loop_base = torch.tensor([[-1.08, 0.0, -0.58], [1.08, 0.0, -0.58], [1.08, 0.0, 0.58], [-1.08, 0.0, 0.58]], device=DEV)
        for sign, col_c in [(1.0, [0.28, 1.45, 0.88]), (-1.0, [0.34, 0.82, 1.45])]:
            for dr, w_m in [(-r_smear, 0.32), (0.0, 1.15), (r_smear, 0.32)]:
                lp = loop_base.clone()
                lp[:, 1] = sign * (0.94 + dr)
                lp = rot_x_gpu(rot_y_gpu(lp, ay), ax)
                lp_next = torch.roll(lp, shifts=-1, dims=0)
                lpts, lcols = sample_segments_gpu(lp, lp_next,
                                                  torch.tensor(col_c, device=DEV).view(1, 3).expand(4, 3) * (w_m * mirror_a),
                                                  samples=95)
                splat_3d_gpu(hdr, lpts, lcols, cam_z=5.6, fov=1020.0, spread=1 if w_m > 0.8 else 0)
                if w_m > 0.8:
                    # Bright holonomy bead racing around both mirror loops
                    st = (t * 2.4) % 4.0
                    si = int(st); u = st - si
                    bead = (lp[si] * (1.0 - u) + lp_next[si] * u).view(1, 3)
                    splat_3d_gpu(hdr, bead, torch.tensor([[2.6, 2.4, 1.7]], device=DEV), cam_z=5.6, fov=1020.0, spread=1)

@torch.no_grad()
def render_act4_gpu(t, hdr):
    loc = (t - 29.0) / 11.0
    melt = smoothstep((loc - 0.10) / 0.72)
    alpha_aniso = 0.72 * (1.0 - melt)
    R_base = 1.65
    rmat = R_base * (1.0 + alpha_aniso * SH4)

    pts = torch.stack([SNX * rmat, SNY * rmat, SNZ * rmat], dim=-1)
    pts = rot_x_gpu(rot_y_gpu(pts, t * 0.52), 0.35 + 0.18 * math.sin(t * 0.4))

    c_start = torch.tensor([[1.35, 0.45, 0.48]], device=DEV)
    c_end = torch.tensor([[0.28, 1.18, 0.96]], device=DEV)
    c_mix = c_start * (1.0 - melt) + c_end * melt
    # Brighter glowing meridians + silky translucent surface points
    cols = c_mix * (0.14 + 0.56 * WIRE_MASK)
    splat_3d_gpu(hdr, pts, cols, cam_z=5.0, fov=1020.0, spread=0)

    # Twin Golden O(4) Orbiting Great-Circle Rings locking onto the sphere!
    ang = torch.linspace(0.0, 2.0 * math.pi, 360, device=DEV)
    rr = R_base * (1.22 - 0.18 * melt)
    for sign, tilt in [(1.0, 0.35), (-1.0, -0.52)]:
        ring = torch.stack([torch.cos(ang) * rr, torch.sin(ang) * rr * math.sin(tilt), torch.sin(ang) * rr * math.cos(tilt)], dim=-1)
        ring = rot_x_gpu(rot_y_gpu(ring, sign * t * 0.72), 0.25)
        rcol = torch.tensor([[1.25, 0.94, 0.38]], device=DEV).expand_as(ring) * 0.75
        splat_3d_gpu(hdr, ring, rcol, cam_z=5.0, fov=1020.0, spread=1)

@torch.no_grad()
def render_act5_gpu(t, hdr):
    loc = (t - 40.0) / 10.0
    ay = 0.55 + 0.36 * math.sin(t * 0.45)
    ax = 0.42
    shift_idx = int((t - 40.0) * 2.0) % 16
    sb0, sb1, sb2 = (shift_idx & 1), ((shift_idx >> 1) & 1), ((shift_idx >> 2) & 1)
    fold = 0.5 + 0.5 * math.sin(loc * math.pi * 2.0 - math.pi * 0.5)
    spacing = 1.08 - 0.24 * fold

    all_p0, all_p1, all_c = [], [], []
    for ix in (-1, 0, 1):
        for iy in (-1, 0, 1):
            for iz in (-0.5, 0.5):
                is_c = (ix == 0 and iy == 0)
                cv = CUBE_V * (0.78 if is_c else 0.62)
                cv[:, 0] += (ix + 0.25 * (sb0 - 0.5)) * spacing
                cv[:, 1] += (iy + 0.25 * (sb1 - 0.5)) * spacing
                cv[:, 2] += (iz + 0.25 * (sb2 - 0.5)) * spacing
                cv = rot_x_gpu(rot_y_gpu(cv, ay), ax)
                all_p0.append(cv[CUBE_EI])
                all_p1.append(cv[CUBE_EJ])
                col = [0.28, 1.45, 0.88] if is_c else ([0.30, 0.68, 1.15] if (ix + iy + int(iz + 0.5)) % 2 == 0 else [0.95, 0.72, 0.32])
                all_c.append(torch.tensor(col, device=DEV).view(1, 3).expand(12, 3) * (0.85 if is_c else 0.42))

    pts, cols = sample_segments_gpu(torch.cat(all_p0, dim=0), torch.cat(all_p1, dim=0), torch.cat(all_c, dim=0), samples=44)
    splat_3d_gpu(hdr, pts, cols, cam_z=5.8, fov=1020.0, spread=0)

    # Radiant 3D 0^{++} Two-Gluon Dipole Core + Orbiting Flux Ring
    dip = torch.tensor([[-0.38, 0.0, 0.0], [0.38, 0.0, 0.0]], device=DEV)
    dip = rot_x_gpu(rot_y_gpu(dip, t * 1.5), ax)
    dpts, dcols = sample_segments_gpu(dip[0:1], dip[1:2], torch.tensor([[1.8, 1.5, 0.85]], device=DEV), samples=60)
    splat_3d_gpu(hdr, dpts, dcols, cam_z=5.8, fov=1020.0, spread=1)
    # Glowing dipole spheres
    for idx_d, dc in [(0, [0.45, 1.85, 1.75]), (1, [1.85, 1.35, 0.55])]:
        cloud = dip[idx_d:idx_d + 1] + torch.randn(180, 3, device=DEV) * 0.07
        splat_3d_gpu(hdr, cloud, torch.tensor([dc], device=DEV).expand(180, 3) * 0.9, cam_z=5.8, fov=1020.0, spread=1)

@torch.no_grad()
def render_act6_gpu(t, hdr):
    loc = (t - 50.0) / 10.0
    mon_fade = smoothstep((loc - 0.46) / 0.24)
    ring_a = 1.0 - 0.45 * mon_fade

    # 22 Orbiting Lean 4 Verified Theorem Stars + Halo Ring
    ang22 = torch.linspace(0.0, 2.0 * math.pi, 23, device=DEV)[:-1] + t * 0.45
    rpts = torch.stack([2.35 * torch.cos(ang22), 0.36 * torch.sin(ang22 * 2.0 + t), 2.35 * torch.sin(ang22)], dim=-1)
    rpts = rot_x_gpu(rpts, 0.36)
    rnext = torch.roll(rpts, shifts=-1, dims=0)
    lpts, lcols = sample_segments_gpu(rpts, rnext, torch.tensor([[0.28, 1.15, 0.78]], device=DEV).expand(22, 3) * (0.45 * ring_a), samples=36)
    splat_3d_gpu(hdr, lpts, lcols, cam_z=5.6, fov=1020.0, spread=0)
    # 22 star bursts
    for k in range(22):
        sc = [0.45, 1.75, 1.25] if k % 2 == 0 else [1.85, 1.48, 0.65]
        burst = rpts[k:k + 1] + torch.randn(45, 3, device=DEV) * 0.035
        splat_3d_gpu(hdr, burst, torch.tensor([sc], device=DEV).expand(45, 3) * ring_a, cam_z=5.6, fov=1020.0, spread=1)

    # Continuum Hamiltonian Spectrum Line (Vacuum Ω, Emerald Gap (0, c2), Golden [c2, C_NT] State)
    sa = 1.0 - mon_fade
    if sa > 0.02:
        p0 = torch.tensor([[-2.2, 0.0, 0.0], [-2.2, 0.0, 0.0], [-1.15, 0.0, 0.0]], device=DEV)
        p1 = torch.tensor([[2.2, 0.0, 0.0], [-1.15, 0.0, 0.0], [0.75, 0.0, 0.0]], device=DEV)
        sc = torch.tensor([[0.55, 0.72, 1.05], [0.28, 1.55, 0.92], [1.65, 1.25, 0.45]], device=DEV) * sa
        spts, scols = sample_segments_gpu(p0, p1, sc, samples=180)
        splat_3d_gpu(hdr, spts, scols, cam_z=5.6, fov=1020.0, spread=1)
        # Vacuum Ω blazing white + 0++ resonance state blazing gold
        vac = torch.tensor([[-2.2, 0.0, 0.0]], device=DEV) + torch.randn(140, 3, device=DEV) * 0.045
        splat_3d_gpu(hdr, vac, torch.tensor([[1.8, 1.9, 2.2]], device=DEV).expand(140, 3) * sa, cam_z=5.6, fov=1020.0, spread=1)
        xm = -0.25 + 0.35 * math.sin(t * 2.0)
        res = torch.tensor([[xm, 0.0, 0.0]], device=DEV) + torch.randn(180, 3, device=DEV) * 0.055
        splat_3d_gpu(hdr, res, torch.tensor([[1.95, 1.50, 0.60]], device=DEV).expand(180, 3) * sa, cam_z=5.6, fov=1020.0, spread=1)

ACTS = [
    (0.0,  9.0,  0, render_act1_gpu),
    (9.0,  19.0, 1, render_act2_gpu),
    (19.0, 29.0, 2, render_act3_gpu),
    (29.0, 40.0, 3, render_act4_gpu),
    (40.0, 50.0, 4, render_act5_gpu),
    (50.0, 60.0, 5, render_act6_gpu),
]

# === 7. Launch NVIDIA RTX 4080 NVENC Hardware Encoder Pipe ===
cmd = [
    "ffmpeg", "-y",
    "-f", "rawvideo",
    "-vcodec", "rawvideo",
    "-pix_fmt", "rgb24",
    "-s", f"{W}x{H}",
    "-r", str(FPS),
    "-i", "-",
    "-i", TMP_WAV,
    "-c:v", "h264_nvenc",
    "-preset", "p5",
    "-rc", "vbr",
    "-cq", "18",
    "-b:v", "0",
    "-pix_fmt", "yuv420p",
    "-c:a", "aac",
    "-b:a", "192k",
    "-movflags", "+faststart",
    "-shortest",
    OUT_MP4,
]
print("Launching RTX 4080 CUDA + h264_nvenc 1080p 60s Render (1800 frames)...", flush=True)
proc = subprocess.Popen(cmd, stdin=subprocess.PIPE, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)

try:
    with torch.no_grad():
        for fidx in range(N_FRAMES):
            if fidx % 180 == 0:
                guard()
                el = time.time() - t0_wall
                fps_rate = (fidx / el) if el > 0.5 and fidx > 0 else 0.0
                print(f"  [RTX 4080] Frame {fidx:4d}/{N_FRAMES} ({100.0*fidx/N_FRAMES:5.1f}%) | {fps_rate:5.1f} fps | elapsed {el:4.1f}s", flush=True)

            t = fidx / FPS
            hdr = BG_GPU.clone()

            # Twinkling cosmic starfield on GPU
            tw = 0.45 + 0.55 * torch.sin(t * 1.45 + STARS_P)
            scol = STARS_COL * tw.unsqueeze(-1)
            flat = hdr.view(3, -1)
            flat.index_add_(1, STARS_Y * W + STARS_X, scol.t())

            # Active 3D Act
            act_t0, act_t1, ov_idx, fn = ACTS[-1]
            for a in ACTS:
                if a[0] <= t < a[1]:
                    act_t0, act_t1, ov_idx, fn = a
                    break
            fn(t, hdr)

            # GPU Volumetric Bloom + ACES Filmic Tone Mapping
            img = apply_bloom_and_tonemap(hdr)

            # Composite Scene Overlay (HUD + Formula Card) on GPU
            s_alpha = fade_window(t, act_t0, act_t1, fi=0.75, fo=0.75)
            if t < 54.6 and s_alpha > 0.01:
                ov_rgb, ov_a = SCENE_OVS[ov_idx]
                a_eff = ov_a * s_alpha
                img = img * (1.0 - a_eff) + ov_rgb * a_eff

            # Opening Title Card (0.0 - 3.2s)
            if t < 3.2:
                oa = fade_window(t, 0.12, 3.15, fi=0.65, fo=0.95)
                if oa > 0.01:
                    a_eff = OPEN_OV[1] * oa
                    img = img * (1.0 - a_eff) + OPEN_OV[0] * a_eff

            # Closing Grand Line Monument (54.4 - 60.0s)
            if t >= 54.4:
                ca = smoothstep((t - 54.4) / 1.35) * smoothstep((60.0 - t) / 0.85)
                if ca > 0.01:
                    a_eff = CLOSE_OV[1] * ca
                    img = img * (1.0 - a_eff) + CLOSE_OV[0] * a_eff

            # Sleek Golden Cinema Progress Bar at Bottom (6px)
            px_prog = max(1, min(W, int(W * (t / DURATION))))
            img[:, H - 6:H, :] = torch.tensor([0.07, 0.11, 0.20], device=DEV).view(3, 1, 1)
            img[:, H - 6:H, :px_prog] = torch.tensor([0.96, 0.75, 0.37], device=DEV).view(3, 1, 1)

            # Global fade in / out
            if t < 0.75 or t > DURATION - 1.2:
                gfade = min(smoothstep(t / 0.75), smoothstep((DURATION - t) / 1.2))
                img = img * gfade

            # Convert (3, H, W) float -> (H, W, 3) uint8 & stream to NVENC
            u8 = img.mul(255.0).clamp(0, 255).to(torch.uint8).permute(1, 2, 0).contiguous().cpu().numpy()
            proc.stdin.write(u8.tobytes())

    proc.stdin.close()
    stderr_out = proc.stderr.read().decode("utf-8", errors="replace")
    ret = proc.wait()
    if ret != 0:
        print("NVENC FFMPEG ERROR:", stderr_out[-1200:], flush=True)
        raise SystemExit(ret)
finally:
    if os.path.exists(TMP_WAV):
        try:
            os.remove(TMP_WAV)
        except OSError:
            pass

sz = os.path.getsize(OUT_MP4)
el_tot = time.time() - t0_wall
print(f"RTX 4080 RENDER COMPLETE: {OUT_MP4} ({sz:,} bytes | {N_FRAMES/el_tot:.1f} avg fps | total {el_tot:.1f}s)", flush=True)
