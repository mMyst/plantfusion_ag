import os
import re
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.patches import Rectangle, Polygon
from matplotlib.lines import Line2D

# ==========================================
# 1. PARAMÈTRES ET CONFIGURATION
# ==========================================
CHEMIN_BASE = "C:/Users/agrumel/Documents/Data/Simul LUBBAC"
CHEMIN_SUFFIXE = "light/vtk"

CONFIG_ROUTAGE = {
    #"WheatLuz_LUBBAC_emergence_adel": [2,3,5,9], #[2, 3, 4, 5, 6, 7, 8, 9], #
    #"Wheat_LUBBAC_AdelChapitre_025": [1],
    "Wheat_LUBBAC_AdelChapitre_vf": [1],

}

FICHIER_CSV = r"C:\Users\agrumel\Code\Python_Ecophy\plantfusion_ag\resultats_taux_couv_detaille.csv"

DATE_SEMIS = pd.to_datetime("2024-11-18")  # Jour 0 (DAS 0)
DATE_LIMITE = "2025-04-09"                 # Appliquée à tous les graphiques et métriques (None pour désactiver)

X_DOMAINE = 0.3
RESOLUTION = 0.001
HAUTEUR_CIBLE = 600
LARGEUR_CIBLE = 1150
DECALAGE_X = 0

DOSSIER_SAUVEGARDE = r"C:\Users\agrumel\Documents\Data\Simul LUBBAC\Sauvergardes_Figures\latest\Taux_couverture_zones_X"


# ==========================================
# 2. CALCUL DU TAUX DE COUVERTURE DEPUIS LE VTK
# ==========================================
def generer_vtk_taux_couverture_spatial(dossier_vtk, doy, X_dom, res, h_cible, w_cible):
    """
    Lit le fichier VTK, rastérise la scène globale puis calcule la couverture de
    chaque zone PAR RAPPORT AU CARRÉ ENTIER (Total = Center + Side + IR).
    """
    if not os.path.exists(dossier_vtk):
        return None

    fichiers = os.listdir(dossier_vtk)
    chemin_vtk = None
    doy_str = str(doy).zfill(3)

    motif = rf"^.*_\d+{doy_str}13\.vtk$"
    for f in fichiers:
        if re.match(motif, f):
            chemin_vtk = os.path.join(dossier_vtk, f)
            break

    if not chemin_vtk:
        return None

    with open(chemin_vtk, 'r') as f:
        texte = f.read()

    try:
        deb_pts = texte.find("POINTS")
        fin_pts = texte.find("CELLS")
        pts = np.array([
            float(x) for l in texte[deb_pts:fin_pts].strip().split('\n')[1:] for x in l.split()
        ]).reshape(-1, 3)

        deb_cells = texte.find("CELLS")
        fin_cells = texte.find("CELL_TYPES")
        cells = np.array([
            int(x) for l in texte[deb_cells:fin_cells].strip().split('\n')[1:] for x in l.split()
        ]).reshape(-1, 4)[:, 1:]
    except Exception:
        return None

    taille_base = int(X_dom / res)
    z_buffer_base = np.full((taille_base, taille_base), -np.inf)

    def f_bary(v0, v1, p):
        return (v1[0] - v0[0]) * (p[1] - v0[1]) - (v1[1] - v0[1]) * (p[0] - v0[0])

    for dx in [-X_dom, 0.0, X_dom]:
        for dy in [-X_dom, 0.0, X_dom]:
            pts_dec = pts.copy()
            pts_dec[:, 0] += dx
            pts_dec[:, 1] += dy

            for tri in cells:
                v0, v1, v2 = pts_dec[tri[0]], pts_dec[tri[1]], pts_dec[tri[2]]
                v0_p, v1_p, v2_p = v0[:2] / res, v1[:2] / res, v2[:2] / res

                min_x = max(0, int(np.floor(min(v0_p[0], v1_p[0], v2_p[0]))))
                max_x = min(taille_base - 1, int(np.ceil(max(v0_p[0], v1_p[0], v2_p[0]))))
                min_y = max(0, int(np.floor(min(v0_p[1], v1_p[1], v2_p[1]))))
                max_y = min(taille_base - 1, int(np.ceil(max(v0_p[1], v1_p[1], v2_p[1]))))

                if min_x > max_x or min_y > max_y:
                    continue
                aire = f_bary(v0_p, v1_p, v2_p)
                if aire == 0:
                    continue

                for py in range(min_y, max_y + 1):
                    for px in range(min_x, max_x + 1):
                        p = [px + 0.5, py + 0.5]
                        w0 = f_bary(v1_p, v2_p, p)
                        w1 = f_bary(v2_p, v0_p, p)
                        w2 = f_bary(v0_p, v1_p, p)

                        est_dedans = (w0 >= 0 and w1 >= 0 and w2 >= 0) if aire > 0 else (w0 <= 0 and w1 <= 0 and w2 <= 0)
                        if est_dedans:
                            z = (w0 * v0[2] + w1 * v1[2] + w2 * v2[2]) / aire
                            if z > z_buffer_base[py, px]:
                                z_buffer_base[py, px] = z

    z_buffer_base = np.where(z_buffer_base == -np.inf, 0.0, 1.0)
    if DECALAGE_X != 0:
        z_buffer_base = np.roll(z_buffer_base, shift=DECALAGE_X, axis=1)

    reps_y = int(np.ceil(h_cible / taille_base))
    reps_x = int(np.ceil(w_cible / taille_base))

    img_tuilee = np.tile(z_buffer_base, (reps_y, reps_x))
    img_tuilee = img_tuilee[:h_cible, :w_cible]

    # Masquage spatial sur le motif de 300 mm
    cols = np.arange(w_cible)
    rem = cols % taille_base

    col_mask_side = (rem < 50) | (rem >= 250)
    col_mask_center = (rem >= 100) & (rem < 200)
    col_mask_ir = ((rem >= 50) & (rem < 100)) | ((rem >= 200) & (rem < 250))

    mask_side = np.tile(col_mask_side, (h_cible, 1))
    mask_center = np.tile(col_mask_center, (h_cible, 1))
    mask_ir = np.tile(col_mask_ir, (h_cible, 1))

    total_pixels = img_tuilee.size

    return {
        "Total": np.sum(img_tuilee) / total_pixels,
        "Side": np.sum(img_tuilee[mask_side]) / total_pixels,
        "Center": np.sum(img_tuilee[mask_center]) / total_pixels,
        "IR": np.sum(img_tuilee[mask_ir]) / total_pixels,
    }


# ==========================================
# 3. FONCTIONS MÉTRIQUES & VISUELS
# ==========================================
def calculer_metriques(obs, sim):
    """
    Calcule RMSE, nRMSE (%, normalisée par la moyenne observée), R² (Pearson) et Biais (Sim - Obs).
    """
    obs = np.asarray(obs, dtype=float)
    sim = np.asarray(sim, dtype=float)
    mask = np.isfinite(obs) & np.isfinite(sim)
    obs, sim = obs[mask], sim[mask]

    if len(obs) == 0:
        return {"RMSE": np.nan, "nRMSE": np.nan, "R2": np.nan, "Bias": np.nan}

    diff = sim - obs
    rmse = float(np.sqrt(np.mean(diff ** 2)))
    mean_obs = float(np.mean(obs))
    nrmse = (rmse / mean_obs * 100.0) if mean_obs > 0 else np.nan
    bias = float(np.mean(diff))

    if len(obs) > 1 and np.std(obs) > 0 and np.std(sim) > 0:
        r2 = float(np.corrcoef(obs, sim)[0, 1] ** 2)
    else:
        r2 = np.nan

    return {"RMSE": rmse, "nRMSE": nrmse, "R2": r2, "Bias": bias}


def dessiner_schema_carre(ax, mode_side="alfalfa"):
    """
    Dessine le schéma 6x6 (Side | IR | Center | IR | Side).
    mode_side : 'alfalfa', 'wheat', ou 'hatched' (hachuré alterné).
    """
    ax.add_patch(Rectangle((1, 0), 1, 6, facecolor="peru", alpha=0.75, edgecolor="none"))
    ax.add_patch(Rectangle((2, 0), 2, 6, facecolor="limegreen", alpha=0.75, edgecolor="none"))
    ax.add_patch(Rectangle((4, 0), 1, 6, facecolor="peru", alpha=0.75, edgecolor="none"))

    if mode_side == "hatched":
        step = 0.45
        for x0 in (0.0, 5.0):
            cs = np.arange(-1.0 - x0, 6.0 - x0 + step, step)
            corners = [(x0, 0.0), (x0 + 1.0, 0.0), (x0 + 1.0, 6.0), (x0, 6.0)]
            for idx, c1 in enumerate(cs):
                c2 = c1 + step
                pts = [(cx, cy) for cx, cy in corners if c1 - 1e-9 <= cy - cx <= c2 + 1e-9]
                for cc in (c1, c2):
                    for px, py in [(x0, x0 + cc), (x0 + 1.0, x0 + 1.0 + cc), (-cc, 0.0), (6.0 - cc, 6.0)]:
                        if x0 - 1e-9 <= px <= x0 + 1.0 + 1e-9 and -1e-9 <= py <= 6.0 + 1e-9:
                            pts.append((px, py))
                uniq = []
                for p in pts:
                    if not any(abs(p[0] - q[0]) < 1e-6 and abs(p[1] - q[1]) < 1e-6 for q in uniq):
                        uniq.append(p)
                if len(uniq) >= 3:
                    mx = sum(p[0] for p in uniq) / len(uniq)
                    my = sum(p[1] for p in uniq) / len(uniq)
                    uniq.sort(key=lambda p: np.arctan2(p[1] - my, p[0] - mx))
                    col = "mediumorchid" if idx % 2 == 0 else "forestgreen"
                    ax.add_patch(Polygon(uniq, closed=True, facecolor=col, alpha=0.75, edgecolor="none"))
    else:
        col_side = "mediumorchid" if mode_side == "alfalfa" else "forestgreen"
        ax.add_patch(Rectangle((0, 0), 1, 6, facecolor=col_side, alpha=0.75, edgecolor="none"))
        ax.add_patch(Rectangle((5, 0), 1, 6, facecolor=col_side, alpha=0.75, edgecolor="none"))

    for i in range(1, 6):
        ax.plot([i, i], [0, 6], color="white", linewidth=0.9)
        ax.plot([0, 6], [i, i], color="white", linewidth=0.9)
    ax.add_patch(Rectangle((0, 0), 6, 6, facecolor="none", edgecolor="#333333", linewidth=1.2))

    for x_pos, lbl in [(0.5, "Side"), (1.5, "IR"), (3.0, "Center"), (4.5, "IR"), (5.5, "Side")]:
        ax.text(x_pos, -0.55, lbl, ha="center", va="center", fontsize=8, fontweight="bold", color="#333333")

    ax.set_xlim(-0.2, 6.2)
    ax.set_ylim(-1.1, 6.2)
    ax.set_aspect("equal", adjustable="box")
    ax.set_title("Square layout (6×6)", fontsize=9.5, fontweight="bold", pad=4)
    ax.axis("off")


def tracer_aires_obs_vs_sim(df_plot, simulation, date_limite, chemin_sortie):
    """
    Génère une figure en aires empilées : Observations à gauche | Simulations à droite,
    avec légende unifiée et schéma 6x6 à droite.
    """
    is_wheatluz = "WheatLuz" in simulation
    lbl_side = "Side (Alfalfa)" if is_wheatluz else "Side (Wheat)"
    col_side = "mediumorchid" if is_wheatluz else "forestgreen"
    mode_side = "alfalfa" if is_wheatluz else "wheat"

    das = df_plot['DAS'].values
    dates = df_plot['Date'].values

    fig = plt.figure(figsize=(15, 5.4))
    gs = gridspec.GridSpec(1, 3, width_ratios=[1, 1, 0.52], wspace=0.14)

    ax_obs = fig.add_subplot(gs[0, 0])
    ax_sim = fig.add_subplot(gs[0, 1], sharey=ax_obs)
    gs_right = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[0, 2], height_ratios=[1.1, 1], hspace=0.25)
    ax_leg = fig.add_subplot(gs_right[0, 0])
    ax_sch = fig.add_subplot(gs_right[1, 0])

    panneaux = [
        (
            ax_obs, "Observations (CSV)", True,
            df_plot['Obs_Center_moy'].values, df_plot['Obs_Side_moy'].values, df_plot['Obs_IR_moy'].values,
            df_plot['Obs_Total_moy'].values, df_plot['Obs_Total_std'].values
        ),
        (
            ax_sim, "Simulations (VTK)", False,
            df_plot['Sim_Center'].values, df_plot['Sim_Side'].values, df_plot['Sim_IR'].values,
            df_plot['Sim_Total'].values, None
        ),
    ]

    for ax, titre_panel, show_y, y_center, y_side, y_ir, y_tot, y_std in panneaux:
        ax.stackplot(
            das, y_center, y_side, y_ir,
            colors=["limegreen", col_side, "peru"],
            alpha=0.75, edgecolor="white", linewidth=0.6
        )

        if y_std is not None:
            ax.errorbar(
                das, y_tot, yerr=y_std,
                fmt='s-', color='#262626', linewidth=1.4, markersize=4.2, capsize=2.5, zorder=5
            )
        else:
            ax.plot(
                das, y_tot,
                's-', color='#262626', linewidth=1.4, markersize=4.2, zorder=5
            )

        ax.set_xlabel("Days after sowing (DAS)", fontweight="bold")
        if show_y:
            ax.set_ylabel("Ground cover fraction", fontweight="bold")
        else:
            ax.tick_params(labelleft=False)

        ax.set_xticks(das)
        ax.tick_params(axis='x', labelsize=8.5)
        ax.set_ylim(0, 1.05)
        ax.grid(True, linestyle='--', alpha=0.5)

        ax2 = ax.twiny()
        ax2.set_xlim(ax.get_xlim())
        ax2.set_xticks(das)
        ax2.set_xticklabels(dates, rotation=45, ha='left', fontsize=8)
        ax2.set_title(titre_panel, fontweight="bold", fontsize=11, pad=12)

    ax_leg.axis("off")
    handles = [
        Rectangle((0, 0), 1, 1, facecolor="peru", alpha=0.75, label="Inter-row (IR)"),
        Rectangle((0, 0), 1, 1, facecolor=col_side, alpha=0.75, label=lbl_side),
        Rectangle((0, 0), 1, 1, facecolor="limegreen", alpha=0.75, label="Center (Wheat)"),
        Line2D([0], [0], color="#262626", marker="s", markersize=5, linewidth=1.4, label="Total (Obs: mean ± SD)")
    ]
    ax_leg.legend(
        handles=handles, title="Zone",
        title_fontproperties={'weight': 'bold', 'size': 10},
        loc="center", frameon=False, fontsize=9
    )

    dessiner_schema_carre(ax_sch, mode_side=mode_side)

    titre_global = f"Ground Cover Dynamics by Zone (Relative to Full Square) — {simulation}"
    if date_limite:
        titre_global += f" (≤ {pd.to_datetime(date_limite).strftime('%d/%m/%Y')})"
    fig.suptitle(titre_global, fontweight="bold", fontsize=13, y=1.08)

    plt.savefig(chemin_sortie, dpi=150, bbox_inches="tight")
    plt.close()


def tracer_rmse_par_canal(df_sim, simulation, date_limite, chemin_sortie):
    """
    Génère une figure 2x2 avec un sous-graphique par canal (Total, Center, Side, IR)
    affichant RMSE, nRMSE (%), R² et Biais, et retourne la liste des métriques calculées.
    """
    is_wheatluz = "WheatLuz" in simulation
    lbl_side = "Side (Alfalfa)" if is_wheatluz else "Side (Wheat)"
    col_side = "mediumorchid" if is_wheatluz else "forestgreen"

    canaux = [
        ("Total",          "Obs_Total_moy",  "Obs_Total_std",  "Sim_Total",  "#333333",  "o"),
        ("Center (Wheat)", "Obs_Center_moy", "Obs_Center_std", "Sim_Center", "limegreen", "^"),
        (lbl_side,         "Obs_Side_moy",   "Obs_Side_std",   "Sim_Side",   col_side,   "v"),
        ("Inter-row (IR)", "Obs_IR_moy",     "Obs_IR_std",     "Sim_IR",     "peru",     "D"),
    ]

    fig, axes = plt.subplots(2, 2, figsize=(10.5, 9.8))
    metriques_rows = []

    for ax, (nom_canal, col_obs, col_std, col_sim, couleur, marqueur) in zip(axes.flatten(), canaux):
        obs = df_sim[col_obs].values
        obs_std = df_sim[col_std].values
        sim = df_sim[col_sim].values

        m = calculer_metriques(obs, sim)
        metriques_rows.append({
            "Simulation": simulation,
            "Channel": nom_canal,
            "N": int(np.sum(np.isfinite(obs) & np.isfinite(sim))),
            "RMSE": m["RMSE"],
            "nRMSE_pct": m["nRMSE"],
            "R2": m["R2"],
            "Bias": m["Bias"],
        })

        ax.errorbar(obs, sim, xerr=obs_std, fmt='none', ecolor='gray', alpha=0.45, capsize=2, zorder=2)
        ax.scatter(
            obs, sim, color=couleur, marker=marqueur, s=60,
            edgecolor='black', linewidth=0.7, alpha=0.9, zorder=3
        )

        max_val = np.nanmax(np.concatenate([obs + obs_std, sim])) if len(obs) > 0 else 1.0
        limite = max(max_val * 1.12, 0.05)

        ax.plot([0, limite], [0, limite], color='red', linestyle='--', linewidth=1.3, zorder=1, label='1:1 line')

        txt_nrmse = f"{m['nRMSE']:.1f}%" if np.isfinite(m['nRMSE']) else "N/A"
        txt_r2 = f"{m['R2']:.3f}" if np.isfinite(m['R2']) else "N/A"
        txt_stats = (
            f"RMSE  = {m['RMSE']:.4f}\n"
            f"nRMSE = {txt_nrmse}\n"
            f"R²    = {txt_r2}\n"
            f"Bias  = {m['Bias']:+.4f}"
        )
        ax.text(
            0.04, 0.96, txt_stats, transform=ax.transAxes,
            va='top', ha='left', fontsize=9, family='monospace',
            bbox=dict(boxstyle='round,pad=0.4', facecolor='white', alpha=0.88, edgecolor='gray')
        )

        ax.set_title(nom_canal, fontweight='bold', fontsize=11)
        ax.set_xlabel("Observed (CSV)", fontweight='bold')
        ax.set_ylabel("Simulated (VTK)", fontweight='bold')
        ax.set_xlim(0, limite)
        ax.set_ylim(0, limite)
        ax.set_aspect('equal', adjustable='box')
        ax.grid(True, linestyle=':', alpha=0.6, zorder=0)

    titre_global = f"Observed vs Simulated by Channel — {simulation}"
    if date_limite:
        titre_global += f" (≤ {pd.to_datetime(date_limite).strftime('%d/%m/%Y')})"
    fig.suptitle(titre_global, fontweight='bold', fontsize=13, y=0.99)

    plt.tight_layout(rect=[0, 0, 1, 0.96])
    plt.savefig(chemin_sortie, dpi=150, bbox_inches='tight')
    plt.close()

    return metriques_rows


# ==========================================
# 4. EXTRACTION DU CSV ET COMPARAISON
# ==========================================
if __name__ == "__main__":
    print("=======================================")
    print("COMPARAISON DÉTAILLÉE PAR ZONE (Ratio / Carré entier)")
    print("=======================================")

    if not os.path.exists(DOSSIER_SAUVEGARDE):
        os.makedirs(DOSSIER_SAUVEGARDE)

    try:
        df_csv = pd.read_csv(FICHIER_CSV, sep=',')
        try:
            df_csv['Date_dt'] = pd.to_datetime(df_csv['Date'], format='%d/%m/%Y')
        except ValueError:
            df_csv['Date_dt'] = pd.to_datetime(df_csv['Date'], dayfirst=True)

        df_csv['DAS'] = (df_csv['Date_dt'] - DATE_SEMIS).dt.days
        df_csv['DOY'] = df_csv['Date_dt'].dt.dayofyear
        df_csv['Date_Affiche'] = df_csv['Date_dt'].dt.strftime('%d/%m')

        col_ir_moy = 'Moyenne_IR_Carre' if 'Moyenne_IR_Carre' in df_csv.columns else 'Moyenne_Ir_Carre'
        col_ir_std = 'SD_IR_Carre' if 'SD_IR_Carre' in df_csv.columns else 'SD_Ir_Carre'

        print(f"✅ CSV détaillé chargé avec succès. {df_csv['DAS'].nunique()} jours d'observation détectés.")
    except Exception as e:
        print(f"🛑 Erreur fatale : Impossible de traiter '{FICHIER_CSV}' ({e})")
        exit()

    resultats = []

    for simulation, bacs_reels in CONFIG_ROUTAGE.items():
        dossier_vtk = os.path.join(CHEMIN_BASE, simulation, CHEMIN_SUFFIXE).replace('\\', '/')

        if not os.path.exists(dossier_vtk):
            print(f"\n⚠️ IGNORÉ : Dossier VTK introuvable : {dossier_vtk}")
            continue

        print(f"\n>> Traitement : {simulation} (Bacs: {bacs_reels})")
        df_simul = df_csv[df_csv['Bac'].isin(bacs_reels)]

        if df_simul.empty:
            continue

        df_obs_stats = df_simul.groupby(['DAS', 'DOY', 'Date_dt', 'Date_Affiche']).agg(
            Obs_Total_moy=('Moyenne_Total', 'mean'),
            Obs_Total_std=('SD_Total', 'mean'),
            Obs_Side_moy=('Moyenne_Side_Carre', 'mean'),
            Obs_Side_std=('SD_Side_Carre', 'mean'),
            Obs_Center_moy=('Moyenne_Center_Carre', 'mean'),
            Obs_Center_std=('SD_Center_Carre', 'mean'),
            Obs_IR_moy=(col_ir_moy, 'mean'),
            Obs_IR_std=(col_ir_std, 'mean'),
        ).reset_index().sort_values(by='DAS')

        for col_std in ['Obs_Total_std', 'Obs_Side_std', 'Obs_Center_std', 'Obs_IR_std']:
            df_obs_stats[col_std] = df_obs_stats[col_std].fillna(0.0)

        for _, row in df_obs_stats.iterrows():
            taux_simul = generer_vtk_taux_couverture_spatial(
                dossier_vtk, int(row['DOY']), X_DOMAINE, RESOLUTION, HAUTEUR_CIBLE, LARGEUR_CIBLE
            )

            if taux_simul is not None:
                diff_tot = taux_simul["Total"] - row['Obs_Total_moy']
                print(
                    f"  - DAS {int(row['DAS']):3d} ({row['Date_Affiche']}) | "
                    f"Sim Total: {taux_simul['Total']:.3f} | Obs Total: {row['Obs_Total_moy']:.3f} | Diff: {diff_tot:+.3f}"
                )

                resultats.append({
                    "Simulation": simulation,
                    "DAS": int(row['DAS']),
                    "Date_dt": row['Date_dt'],
                    "Date": row['Date_Affiche'],

                    "Sim_Total": taux_simul["Total"],
                    "Sim_Center": taux_simul["Center"],
                    "Sim_Side": taux_simul["Side"],
                    "Sim_IR": taux_simul["IR"],

                    "Obs_Total_moy": row['Obs_Total_moy'],   "Obs_Total_std": row['Obs_Total_std'],
                    "Obs_Center_moy": row['Obs_Center_moy'], "Obs_Center_std": row['Obs_Center_std'],
                    "Obs_Side_moy": row['Obs_Side_moy'],     "Obs_Side_std": row['Obs_Side_std'],
                    "Obs_IR_moy": row['Obs_IR_moy'],         "Obs_IR_std": row['Obs_IR_std'],
                })

    # ==========================================
    # 5. EXPORT CSV ET FIGURES (FILTRÉES PAR DATE_LIMITE)
    # ==========================================
    if resultats:
        df_res = pd.DataFrame(resultats)
        df_res.to_csv(
            os.path.join(DOSSIER_SAUVEGARDE, "Comparaison_Spatiale_Zones_Carre.csv"),
            index=False, sep=';', decimal=','
        )

        # Filtrage par DATE_LIMITE appliqué à tous les graphiques et aux métriques
        df_graphes = df_res.copy()
        if DATE_LIMITE is not None:
            date_seuil = pd.to_datetime(DATE_LIMITE)
            df_graphes = df_graphes[df_graphes['Date_dt'] <= date_seuil]
            print(f"\nℹ️ Graphiques et métriques restreints aux dates <= {date_seuil.strftime('%Y-%m-%d')}")

        if not df_graphes.empty:
            toutes_metriques = []

            for simulation in df_graphes['Simulation'].unique():
                df_plot = df_graphes[df_graphes['Simulation'] == simulation].sort_values(by='DAS')
                is_wheatluz = "WheatLuz" in simulation

                lbl_center = "Center (Wheat)"
                lbl_side = "Side (Alfalfa)" if is_wheatluz else "Side (Wheat)"
                color_side = 'mediumorchid' if is_wheatluz else 'forestgreen'

                # 1) Graphique en courbes superposées
                fig, ax1 = plt.subplots(figsize=(12, 7))

                ax1.plot(df_plot['DAS'], df_plot['Sim_Total'], marker='o', linestyle='-', linewidth=2.2, color='black', label='Sim - Total')
                ax1.errorbar(df_plot['DAS'], df_plot['Obs_Total_moy'], yerr=df_plot['Obs_Total_std'], fmt='s--', color='gray', label='Obs - Total')

                ax1.plot(df_plot['DAS'], df_plot['Sim_Center'], marker='^', linestyle='-', linewidth=2, color='green', label=f'Sim - {lbl_center}')
                ax1.errorbar(df_plot['DAS'], df_plot['Obs_Center_moy'], yerr=df_plot['Obs_Center_std'], fmt='^--', color='limegreen', label=f'Obs - {lbl_center}')

                ax1.plot(df_plot['DAS'], df_plot['Sim_Side'], marker='v', linestyle='-', linewidth=2, color='purple' if is_wheatluz else 'darkgreen', label=f'Sim - {lbl_side}')
                ax1.errorbar(df_plot['DAS'], df_plot['Obs_Side_moy'], yerr=df_plot['Obs_Side_std'], fmt='v--', color=color_side, label=f'Obs - {lbl_side}')

                ax1.plot(df_plot['DAS'], df_plot['Sim_IR'], marker='D', linestyle='-', linewidth=2, color='saddlebrown', label='Sim - Inter-row (IR)')
                ax1.errorbar(df_plot['DAS'], df_plot['Obs_IR_moy'], yerr=df_plot['Obs_IR_std'], fmt='D--', color='peru', label='Obs - Inter-row (IR)')

                titre_courbes = f"Ground Cover Dynamics by Zone (Relative to Full Square) — {simulation}"
                if DATE_LIMITE:
                    titre_courbes += f" (≤ {pd.to_datetime(DATE_LIMITE).strftime('%d/%m/%Y')})"
                ax1.set_title(titre_courbes + "\n", fontweight='bold')
                ax1.set_xlabel("Days after sowing (DAS)", fontweight='bold')
                ax1.set_ylabel("Ground cover fraction", fontweight='bold')
                ax1.set_xticks(df_plot['DAS'].astype(int))
                ax1.set_ylim(0, 1.05)
                ax1.legend(loc="center left", bbox_to_anchor=(1.02, 0.5), borderaxespad=0.)
                ax1.grid(True, linestyle='--', alpha=0.5)

                ax2 = ax1.twiny()
                ax2.set_xlim(ax1.get_xlim())
                ax2.set_xticks(df_plot['DAS'].values)
                ax2.set_xticklabels(df_plot['Date'].values, rotation=45, ha='left', fontsize=8.5)
                ax2.set_xlabel("Date (DD/MM)", fontweight='bold')

                plt.savefig(os.path.join(DOSSIER_SAUVEGARDE, f"Evolution_Zones_Carre_{simulation}.png"), dpi=150, bbox_inches='tight')
                plt.close()

                # 2) Graphique en aires empilées : Observations à gauche | Simulations à droite
                chemin_aires = os.path.join(DOSSIER_SAUVEGARDE, f"Aires_Obs_vs_Sim_{simulation}.png")
                tracer_aires_obs_vs_sim(df_plot, simulation, DATE_LIMITE, chemin_aires)
                print(f"✅ Graphique aires enregistré : {chemin_aires}")

                # 3) Graphique RMSE par canal (2x2 : RMSE, nRMSE, R², Bias)
                chemin_rmse = os.path.join(DOSSIER_SAUVEGARDE, f"RMSE_Par_Canal_{simulation}.png")
                rows_m = tracer_rmse_par_canal(df_plot, simulation, DATE_LIMITE, chemin_rmse)
                toutes_metriques.extend(rows_m)
                print(f"✅ Graphique RMSE par canal enregistré : {chemin_rmse}")

            if toutes_metriques:
                df_metriques = pd.DataFrame(toutes_metriques)
                chemin_metriques = os.path.join(DOSSIER_SAUVEGARDE, "Metriques_RMSE_Par_Canal.csv")
                df_metriques.to_csv(chemin_metriques, index=False, sep=';', decimal=',')
                print(f"✅ Tableau des métriques enregistré : {chemin_metriques}")
        else:
            print("\n⚠️ Aucune donnée disponible pour la période DATE_LIMITE sélectionnée.")

    print("\n✅ Traitement spatial terminé. Graphiques enregistrés dans le dossier spécifié.")