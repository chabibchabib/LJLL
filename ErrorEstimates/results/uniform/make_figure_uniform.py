import os, re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri

ROOT    = "."                       # dossier contenant center/ top_left/ top_right/
SOURCES = ["center", "top_left", "top_right"]

KS      = [50, 80, 100, 150]
LEVELS  = [0, 1, 2, 3, 4]
OUT     = "figures_uniform"

# ---------- maillage FreeFEM (savemesh) ----------
def read_mesh(path):
    with open(path) as f:
        nv, nt, _ = map(int, f.readline().split()[:3])
        pts = np.array([f.readline().split()[:2] for _ in range(nv)], float)
        tri = np.array([f.readline().split()[:3] for _ in range(nt)], int) - 1
    return pts, tri

# ---------- solution : header "x y re ..." puis x y re ----------
def read_sol(path):
    d = pd.read_csv(path, sep=r"\s+", skiprows=1, header=None).values
    return d[:, 0], d[:, 1], d[:, 2]          # x, y, Re(u)

# ---------- lecture des erreurs ----------
COLS = [
    "level",
    "h",
    "hmax",
    "nt",
    "ndofFull",
    "ndofPhys",
    "errL2",
    "errH1k",
    "relL2",
    "relH1k"
]
def read_err(path):
    df = pd.read_csv(path, sep=r"\s+", comment="#", header=None)
    if not str(df.iloc[0, 0]).replace(".", "", 1).replace("e", "", 1).replace("-", "").isdigit():
        df = df.iloc[1:].astype(float)      # il y avait un en-tête
    df.columns = COLS[:df.shape[1]]
    return df.astype(float).reset_index(drop=True)

def mesh_path(src, k, lev):  return f"{ROOT}/{src}/mesh_for_k{k}lev{lev}.msh"
def sol_path(src, k, lev):   return f"{ROOT}/{src}/sol_appro_k{k}lev{lev}.dat"

# styles pour distinguer les k
MARKERS = ["o", "s", "^", "D", "v", "P"]
COLORS  = plt.cm.viridis(np.linspace(0.05, 0.9, len(KS)))

# cache des erreurs : errs[src][k] -> DataFrame
errs = {}
for src in SOURCES:
    errs[src] = {k: read_err(f"{ROOT}/{src}/error_k{k}.dat") for k in KS}

for src in SOURCES:
    os.makedirs(f"{OUT}/{src}", exist_ok=True)

    # ===== 1) erreurs vs ndofPhys, une courbe par k =====
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    for k in KS:
        e = errs[src][k]
        ax[0].loglog(e.ndofPhys, e.relL2,  "o-", label=f"$k={k}$")
        ax[1].loglog(e.ndofPhys, e.relH1k, "s-", label=f"$k={k}$")
    ax[0].set_ylabel(r"Rel Error $L^2$")
    ax[1].set_ylabel(r"Rel Error $H^1_k$")
    for a in ax:
        a.set_xlabel("#dofs "); a.grid(True, which="both", alpha=.3); a.legend()
    plt.tight_layout(); plt.savefig(f"{OUT}/{src}/err.pdf"); plt.close()

    # ===== 1b) erreurs vs niveau, une courbe par k =====
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    for i, k in enumerate(KS):
        e = errs[src][k]
        ax[0].semilogy(e.level, e.relL2,  marker=MARKERS[i], color=COLORS[i], label=f"$k={k}$")
        ax[1].semilogy(e.level, e.relH1k, marker=MARKERS[i], color=COLORS[i], label=f"$k={k}$")
    ax[0].set_ylabel(r"Rel Error $L^2$")
    ax[1].set_ylabel(r"Rel Error $H^1_k$")
    for a in ax:
        a.set_xlabel("Level"); a.set_xticks(LEVELS)
        a.grid(True, which="both", alpha=.3); a.legend()
    plt.tight_layout(); plt.savefig(f"{OUT}/{src}/err_vs_level.pdf"); plt.close()

    # ===== 1c) erreurs vs dofs, avec annotation du niveau sur chaque point =====
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.6))
    for i, k in enumerate(KS):
        e = errs[src][k]
        for a, col in zip(ax, ("relL2", "relH1k")):
            a.loglog(e.ndofPhys, e[col], marker=MARKERS[i], color=COLORS[i],
                     label=f"$k={k}$")
            for _, r in e.iterrows():
                a.annotate(f"{int(r.level)}", (r.ndofPhys, r[col]),
                           textcoords="offset points", xytext=(4, 4),
                           fontsize=7, color=COLORS[i])
    ax[0].set_ylabel(r"Rel Error $L^2$")
    ax[1].set_ylabel(r"Rel Error $H^1_k$")
    for a in ax:
        a.set_xlabel("#dofs (annotation : level)")
        a.grid(True, which="both", alpha=.3); a.legend()
    plt.tight_layout(); plt.savefig(f"{OUT}/{src}/err_vs_dofs_levels.pdf"); plt.close()

    # ===== 1d) un graphe par k : L2 et H1k sur le même axe, vs level (et dofs en axe secondaire) =====
    for k in KS:
        e = errs[src][k]
        fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
        # vs level
        ax[0].semilogy(e.level, e.relL2,  "o-", label=r"$L^2$")
        ax[0].semilogy(e.level, e.relH1k, "s-", label=r"$H^1_k$")
        ax[0].set_xlabel("Level"); ax[0].set_xticks(LEVELS)
        ax[0].set_ylabel("Rel Error"); ax[0].set_title(f"$k={k}$ — vs Level")
        # vs dofs
        ax[1].loglog(e.ndofPhys, e.relL2,  "o-", label=r"$L^2$")
        ax[1].loglog(e.ndofPhys, e.relH1k, "s-", label=r"$H^1_k$")
        ax[1].set_xlabel("#dofs"); ax[1].set_ylabel("Rel Error")
        ax[1].set_title(f"$k={k}$ — vs #dofs")
        for a in ax:
            a.grid(True, which="both", alpha=.3); a.legend()
        plt.tight_layout(); plt.savefig(f"{OUT}/{src}/err_k{k}_level_dofs.pdf"); plt.close()

    for k in KS:
        # ===== 2) maillages niveau 0 et 4 =====
        fig, ax = plt.subplots(1, 2, figsize=(10, 4.8))
        for a, lev in zip(ax, (0, 4)):
            p, t = read_mesh(mesh_path(src, k, lev))
            a.triplot(p[:, 0], p[:, 1], t, lw=.25, color="k")
            a.set_aspect("equal"); a.set_title(f"$k={k}$, Level {lev} ({len(t)} Triangles)")
        plt.tight_layout(); plt.savefig(f"{OUT}/{src}/mesh_k{k}.pdf"); plt.close()

        # ===== 3) solutions : référence, niveau 0, niveau 4 =====
        files = [("Reference",          f"{ROOT}/{src}/sol_ref_k{k}.dat"),
                 ("Approx, Lev. 0", sol_path(src, k, 0)),
                 ("Approx, Lev 4", sol_path(src, k, 4))]
        data = [(n, *read_sol(f)) for n, f in files]
        vmax = np.abs(data[0][3]).max()
        fig, ax = plt.subplots(1, 3, figsize=(15, 4.6))
        for a, (name, x, y, u) in zip(ax, data):
            tr = mtri.Triangulation(x, y)      # Delaunay sur les dofs (domaine convexe)
            c = a.tricontourf(tr, u, levels=60, cmap="RdBu_r",
                              vmin=-vmax, vmax=vmax, extend="both")
            a.set_aspect("equal"); a.set_title(rf"Re$(u)$ — {name}")
        fig.colorbar(c, ax=ax, shrink=.8)
        plt.savefig(f"{OUT}/{src}/sol_k{k}.pdf", bbox_inches="tight"); plt.close()

# ===== 4) synthèse : comparaison des sources, une figure par métrique =====
os.makedirs(f"{OUT}/summary", exist_ok=True)
for col, lab, tag in (("relL2", r"Rel Error $L^2$", "L2"),
                      ("relH1k", r"Rel Error $H^1_k$", "H1k")):
    # (a) vs level : une colonne par source, courbes = k
    fig, ax = plt.subplots(1, len(SOURCES), figsize=(5 * len(SOURCES), 4.2), sharey=True)
    for a, src in zip(ax, SOURCES):
        for i, k in enumerate(KS):
            e = errs[src][k]
            a.semilogy(e.level, e[col], marker=MARKERS[i], color=COLORS[i], label=f"$k={k}$")
        a.set_title(src); a.set_xlabel("Level"); a.set_xticks(LEVELS)
        a.grid(True, which="both", alpha=.3)
    ax[0].set_ylabel(lab); ax[0].legend()
    plt.tight_layout(); plt.savefig(f"{OUT}/summary/{tag}_vs_level.pdf"); plt.close()

    # (b) vs dofs : une colonne par source, courbes = k
    fig, ax = plt.subplots(1, len(SOURCES), figsize=(5 * len(SOURCES), 4.2), sharey=True)
    for a, src in zip(ax, SOURCES):
        for i, k in enumerate(KS):
            e = errs[src][k]
            a.loglog(e.ndofPhys, e[col], marker=MARKERS[i], color=COLORS[i], label=f"$k={k}$")
        a.set_title(src); a.set_xlabel("#dofs")
        a.grid(True, which="both", alpha=.3)
    ax[0].set_ylabel(lab); ax[0].legend()
    plt.tight_layout(); plt.savefig(f"{OUT}/summary/{tag}_vs_dofs.pdf"); plt.close()


# ===== 5) synthèse : comparaison des sources maillage uniforme et utilisant des estimateurs, une figure par métrique =====
errs_est = {}
ROOTEST    = "../"                       # dossier  resultats estimateurs contenant center/ top_left/ top_right/
for src in SOURCES:
    errs_est[src] = {k: read_err(f"{ROOTEST}/{src}/error_k{k}.dat") for k in KS}

for col, lab, tag in (("relL2", r"Rel Error $L^2$", "L2"),
                      ("relH1k", r"Rel Error $H^1_k$", "H1k")):
    # (a) vs level : une colonne par source, courbes = k
    fig, ax = plt.subplots(1, len(SOURCES), figsize=(5 * len(SOURCES), 4.2), sharey=True)
    for a, src in zip(ax, SOURCES):
        for i, k in enumerate(KS):
            e = errs[src][k]
            esti = errs_est[src][k]
            a.semilogy(e.level, e[col], marker=MARKERS[i], color=COLORS[i], label=f"$k={k}$" + " uniform", linestyle="--")
            a.semilogy(e.level, esti[col], marker=MARKERS[i], color=COLORS[i], label=f"$k={k}$" )

        a.set_title(src); a.set_xlabel("Level"); a.set_xticks(LEVELS)
        a.grid(True, which="both", alpha=.3)
    ax[0].set_ylabel(lab); ax[0].legend()
    plt.tight_layout(); plt.savefig(f"{OUT}/summary/{tag}_vs_level_univsestimates.pdf"); plt.close()

    # (b) vs dofs : une colonne par source, courbes = k
    fig, ax = plt.subplots(1, len(SOURCES), figsize=(5 * len(SOURCES), 4.2), sharey=True)
    for a, src in zip(ax, SOURCES):
        for i, k in enumerate(KS):
            e = errs[src][k]
            a.loglog(e.ndofPhys, e[col], marker=MARKERS[i], color=COLORS[i], label=f"$k={k}$" + " uniform", linestyle="--")
            esti = errs_est[src][k]
            a.loglog(esti.ndofPhys, esti[col], marker=MARKERS[i], color=COLORS[i], label=f"$k={k}$" )

        a.set_title(src); a.set_xlabel("#dofs")
        a.grid(True, which="both", alpha=.3)
    ax[0].set_ylabel(lab); ax[0].legend()
    plt.tight_layout(); 

    plt.savefig(f"{OUT}/summary/{tag}_vs_dofs_univsestimates.pdf"); plt.close()


print("OK")