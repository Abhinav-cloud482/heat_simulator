import numpy as np
import matplotlib.pyplot as plt
import matplotlib.animation as animation
from matplotlib.widgets import Slider, RadioButtons
from scipy.sparse import diags, kron, identity
from scipy.sparse.linalg import spsolve

# =========================================================
# GRID / PHYSICS PARAMETERS
# =========================================================
N = 60
L = 1.0
dx = L / (N - 1)

alpha_default = 1.0
dt_default = 0.001
source_default = 2.0

steps_per_frame = 2

x = np.linspace(0, L, N)
y = np.linspace(0, L, N)
X, Y = np.meshgrid(x, y)

# =========================================================
# MASK (irregular plate: holes + cutouts)
# =========================================================
mask = np.ones((N, N))

# circular hole
mask[((X - 0.3)**2 + (Y - 0.5)**2) < 0.08**2] = 0

# rectangular hole
mask[(X > 0.7) & (X < 0.85) & (Y > 0.2) & (Y < 0.8)] = 0

# =========================================================
# HEAT SOURCE
# =========================================================
source = np.exp(-40 * ((X - 0.6)**2 + (Y - 0.6)**2))

# =========================================================
# INITIAL CONDITION
# =========================================================
T0 = np.exp(-50 * ((X - 0.5)**2 + (Y - 0.5)**2))
T = T0.copy().reshape(N * N)

# =========================================================
# LAPLACIAN OPERATOR
# =========================================================
def laplacian_matrix(n):
    main = -2 * np.ones(n)
    off = np.ones(n - 1)
    L1D = diags([main, off, off], [0, -1, 1], format="csr")
    I = identity(n, format="csr")
    return kron(I, L1D) + kron(L1D, I)

L2D = laplacian_matrix(N)
I_big = identity(N * N, format="csr")

# =========================================================
# STABILITY GUARD
# =========================================================
def safe_dt(dt, alpha):
    max_dt = 0.2 * dx * dx / (alpha + 1e-12)
    return min(dt, max_dt)

# =========================================================
# SAFE CLEANUP
# =========================================================
def clean(T):
    return np.nan_to_num(T, nan=0.0, posinf=1.0, neginf=0.0)

# =========================================================
# BOUNDARY CONDITIONS
# =========================================================
def apply_bc(T, mode):
    T = T.reshape(N, N)

    if mode == "Fixed":
        T[0, :] = T0.reshape(N, N)[0, :]
        T[-1, :] = T0.reshape(N, N)[-1, :]
        T[:, 0] = T0.reshape(N, N)[:, 0]
        T[:, -1] = T0.reshape(N, N)[:, -1]

    elif mode == "Neumann":
        T[0, :] = T[1, :]
        T[-1, :] = T[-2, :]
        T[:, 0] = T[:, 1]
        T[:, -1] = T[:, -2]

    return T.reshape(N * N)

# =========================================================
# SOLVERS
# =========================================================
def explicit(T, alpha, dt, src_strength):
    dt = safe_dt(dt, alpha)

    T2 = T.reshape(N, N)

    lap = (
        -4 * T2
        + np.roll(T2, 1, 0)
        + np.roll(T2, -1, 0)
        + np.roll(T2, 1, 1)
        + np.roll(T2, -1, 1)
    ) / (dx * dx)

    T2 = T2 + dt * alpha * lap
    T2 += dt * src_strength * source

    T2 *= mask
    return clean(T2).reshape(N * N)


def implicit(T, alpha, dt, src_strength):
    r = alpha * dt / (dx * dx)

    A = I_big - r * L2D
    b = T + dt * src_strength * source.reshape(N * N)

    Tn1 = spsolve(A, b)
    Tn1 = Tn1.reshape(N, N) * mask

    return clean(Tn1).reshape(N * N)


def crank_nicolson(T, alpha, dt, src_strength):
    r = alpha * dt / (dx * dx)

    A = I_big - 0.5 * r * L2D
    B = I_big + 0.5 * r * L2D

    b = B @ T + dt * src_strength * source.reshape(N * N)

    Tn1 = spsolve(A, b)
    Tn1 = Tn1.reshape(N, N) * mask

    return clean(Tn1).reshape(N * N)

# =========================================================
# PLOT SETUP
# =========================================================
fig, ax = plt.subplots()
plt.subplots_adjust(left=0.25, bottom=0.30)

img = ax.imshow(T.reshape(N, N), cmap="hot", origin="lower")
ax.set_title("Heat Diffusion Simulator (Stable Version)")
plt.colorbar(img)

# =========================================================
# SLIDERS
# =========================================================
ax_alpha = plt.axes([0.25, 0.20, 0.65, 0.03])
ax_dt = plt.axes([0.25, 0.15, 0.65, 0.03])
ax_src = plt.axes([0.25, 0.10, 0.65, 0.03])

s_alpha = Slider(ax_alpha, "Alpha", 0.1, 5.0, valinit=alpha_default)
s_dt = Slider(ax_dt, "dt", 0.0001, 0.01, valinit=dt_default)
s_src = Slider(ax_src, "Source", 0.0, 5.0, valinit=source_default)

# =========================================================
# RADIO BUTTONS
# =========================================================
ax_method = plt.axes([0.02, 0.55, 0.18, 0.15])
method = RadioButtons(ax_method, ("Explicit", "Implicit", "CN"))

ax_bc = plt.axes([0.02, 0.35, 0.18, 0.15])
bc = RadioButtons(ax_bc, ("Fixed", "Neumann"))

# =========================================================
# UPDATE LOOP
# =========================================================
def update(frame):
    global T

    alpha = s_alpha.val
    dt = s_dt.val
    src = s_src.val

    solver = method.value_selected
    bc_mode = bc.value_selected

    for _ in range(steps_per_frame):

        if solver == "Explicit":
            T = explicit(T, alpha, dt, src)

        elif solver == "Implicit":
            T = implicit(T, alpha, dt, src)

        else:
            T = crank_nicolson(T, alpha, dt, src)

        T = apply_bc(T, bc_mode)

    img.set_data(T.reshape(N, N))
    return [img]

# IMPORTANT FIX: disables animation memory warning
ani = animation.FuncAnimation(
    fig,
    update,
    interval=30,
    blit=False,
    cache_frame_data=False
)

plt.show()