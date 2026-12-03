# -*- coding: utf-8 -*-
"""
analisi_distribuzioni_socioeco.py

Genera istogrammi di distribuzione (con conteggio per bin, ruotato a 45°)
per le variabili socio-economiche del dataset "Analisi_socio_eco_PER_QGIS.xlsx",
piu' una tabella riassuntiva (PNG) degli outlier per ciascuna variabile.

Autore: script generato con Claude per Enrico Pesce (BETALAB - UniPD)

LOGICA DI BINNING
------------------
Per ogni variabile la larghezza dei bin viene stimata con la regola di
Freedman-Diaconis (2*IQR / n^(1/3)), robusta agli outlier estremi presenti
in praticamente tutte le variabili (redditi, canoni, ecc.). La larghezza
stimata viene poi arrotondata al piu' vicino "numero bello"
(1, 2, 2.5, 5, 10, 20, 25, 50, 100, 250, 500, 1000, ...) cosi' da avere bin
leggibili e proporzionati alla scala/dispersione di ciascuna variabile,
evitando sia bin fissi identici per tutte le variabili (che non avrebbero
senso vista la scala molto diversa tra loro) sia bin con larghezze "brutte"
tipo 517.3.

OUTLIER
-------
Metodo IQR*1.5 (Tukey), calcolato sulla variabile nella sua unita' originale
(prima della eventuale conversione a %).
"""

import os
import textwrap
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker

# Font per tutti i grafici (titoli, assi, legenda, numeri sopra le barre,
# box statistiche): Times New Roman, con una catena di fallback se non e'
# installato nell'ambiente che genera le immagini - matplotlib prova le
# alternative nell'ordine dato e usa la prima che trova:
#   - Liberation Serif: metricamente compatibile con Times New Roman
#     (stesse dimensioni dei caratteri), diffuso su Linux
#   - Nimbus Roman: equivalente storico di Times, diffuso su sistemi
#     con Ghostscript/CUPS (molte distro Linux)
#   - Times: nome alternativo con cui alcuni sistemi (es. macOS, alcune
#     distribuzioni LaTeX) espongono lo stesso font
#   - FreeSerif, DejaVu Serif: ultima spiaggia, sempre presenti quasi
#     ovunque, cosi' il grafico resta comunque in un serif leggibile
#     anche se nessuna delle alternative sopra e' disponibile
# Su Windows/macOS con Times New Roman installato (il caso piu' comune
# per chi scrive la tesi in Word) viene usato quello vero.
plt.rcParams["font.family"] = "serif"
plt.rcParams["font.serif"] = ["Times New Roman", "Liberation Serif",
                               "Nimbus Roman", "Times", "FreeSerif",
                               "DejaVu Serif"]

# ----------------------------------------------------------------------
# CONFIGURAZIONE
# ----------------------------------------------------------------------

INPUT_XLSX = "Analisi_socio_eco_QGIS.xlsx"
SHEET_NAME = "census_tracts"
OUTPUT_DIR = "Output_histograms"

# Variables to analyze:
#   excel_column -> (display label [English], unit, is percentage?)
VARIABILI = {
    "POPOLAZIONE":            ("Population",                   "inhab.", False),
    "FAMIGLIE":                ("Households",                  "n.",     False),
    "%DISOCC":                 ("Share of unemployed people",  "%",      True),
    "%PENSIONATI":             ("Share of retired people",     "%",      True),
    "REDDITO":                 ("Average annual income",       "€",    False),
    "CAPACITÀ DI RISPARMIO":   ("Savings capacity",             "€",    False),
    "PURCHASING_POWER":        ("Purchasing power",            "€",    False),
    "C_AFFITTO":               ("Rent",            "€",    False),
    "%FAM AFFITTO":            ("Share of renter households", "%",      True),
    "C_UTENZE":                ("Utility bill expenditure",    "€",    False),
    "P_bol":                   ("Utility bills weight",        "%",      True),
    "%_PESATA_EDIF_VECCHI":    ("Share of old buildings",      "%",      True),
    "%EDIF_MAL CONS":          ("Share of poorly conserved buildings", "%",      True),
}

# fontsize della legenda (IQR band + Median) e del box statistiche
# (Mean/Median/Q1-Q3/...): modificarli qui per rimpicciolire o ingrandire
# i due riquadri in alto - il posizionamento/le dimensioni dell'asse si
# adattano automaticamente al nuovo fontsize.
LEGEND_FONTSIZE = 12
STATS_BOX_FONTSIZE = 14

# ----------------------------------------------------------------------
# FUNZIONI DI SUPPORTO
# ----------------------------------------------------------------------

def nice_step(raw_step):
    """Arrotonda una larghezza di bin al 'numero bello' piu' vicino
    (1/2/2.5/5/10 x potenza di 10)."""
    if raw_step <= 0:
        return 1.0
    magnitude = 10 ** np.floor(np.log10(raw_step))
    residual = raw_step / magnitude
    if residual <= 1:
        nice = 1
    elif residual <= 2:
        nice = 2
    elif residual <= 2.5:
        nice = 2.5
    elif residual <= 5:
        nice = 5
    else:
        nice = 10
    return nice * magnitude


def compute_nice_bin_width(data_for_width):
    """Stima la larghezza di bin con Freedman-Diaconis (2*IQR/n^(1/3)),
    arrotondata al 'numero bello' piu' vicino."""
    data_for_width = np.asarray(data_for_width)
    n = len(data_for_width)
    q1, q3 = np.percentile(data_for_width, [25, 75])
    iqr = q3 - q1

    if iqr <= 0:
        rng = data_for_width.max() - data_for_width.min()
        n_bins = max(int(np.ceil(np.log2(max(n, 2)) + 1)), 1)
        raw_width = rng / n_bins if rng > 0 else 1.0
    else:
        raw_width = 2 * iqr / (n ** (1 / 3))

    return nice_step(raw_width) if raw_width > 0 else 1.0


def format_number(x, is_pct):
    if is_pct:
        return f"{x:.1f}%"
    if abs(x) >= 1000:
        return f"{x:,.0f}"
    return f"{x:.2f}" if abs(x) < 10 else f"{x:.1f}"


def wrap_legend_label(text, width=24):
    """Va a capo nel testo delle voci di legenda, cosi' la legenda resta
    stretta e non si allarga fino a coprire i bin dell'istogramma."""
    return "\n".join(textwrap.wrap(text, width=width, break_long_words=False))


def fit_bar_labels(fig, ax, labels, slot_width_data,
                    fontsize_start=18, fontsize_min=14,
                    allow_rotation=True, keep_ends=True,
                    rotate_before_thin=False):
    """Sceglie come mostrare una serie di etichette allineate lungo l'asse x
    (una per bin/barra), provando in ordine:
      1) fontsize decrescente (fontsize_start -> fontsize_min), etichette
         orizzontali, una per posizione;
      2a) se rotate_before_thin=True: rotazione a 45 gradi, fontsize_start
          (mostra SEMPRE tutte le etichette - usato per i bin sotto l'asse,
          dove va bene vederle storte ma non va bene perderne meta');
      2b) altrimenti: etichette alternate (una si' una no - con
          keep_ends=True i due estremi, spesso i bin outlier, restano
          sempre visibili), riprovando la stessa scala di fontsize con lo
          spazio raddoppiato (usato per i numeri sopra le barre, che non
          vogliamo mai vedere ruotati);
      3) come ultima spiaggia, l'opzione non scelta al passo 2 (rotazione
         se prima si era provato ad alternare, o viceversa) - in pratica
         quasi mai necessario, perche' ruotato il testo ha molto piu'
         spazio disponibile.
    Ritorna (labels_da_mostrare, fontsize, rotation, ha).
    """
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()

    x0_px = ax.transData.transform((0, 0))[0]
    x1_px = ax.transData.transform((slot_width_data, 0))[0]
    slot_px = abs(x1_px - x0_px)

    def max_label_width_px(labs, fontsize):
        widths = []
        for lab in labs:
            if not lab:
                continue
            probe = ax.text(0, 0, lab, fontsize=fontsize)
            widths.append(probe.get_window_extent(renderer=renderer).width)
            probe.remove()
        return max(widths) if widths else 0

    # 1) fontsize decrescente, un'etichetta per posizione, orizzontale
    for fs in range(fontsize_start, fontsize_min - 1, -1):
        if max_label_width_px(labels, fs) <= slot_px * 0.92:
            return labels, fs, 0, "center"

    if allow_rotation and rotate_before_thin:
        # tutte le etichette, ruotate: nessuna va persa
        return labels, fontsize_start, 45, "right"

    # etichette alternate (una si' una no)
    n = len(labels)
    if keep_ends and n > 1:
        thinned = [lab if (i % 2 == 0 or i in (0, n - 1)) else ""
                   for i, lab in enumerate(labels)]
    else:
        thinned = [lab if i % 2 == 0 else "" for i, lab in enumerate(labels)]
    for fs in range(fontsize_start, fontsize_min - 1, -1):
        if max_label_width_px(thinned, fs) <= slot_px * 2 * 0.92:
            return thinned, fs, 0, "center"

    # ultima spiaggia
    if allow_rotation:
        return labels, fontsize_start, 45, "right"
    return thinned, fontsize_min, 0, "center"


def compute_outliers(data):
    """Regola di Tukey (IQR*1.5). Ritorna dict con statistiche outlier."""
    q1, q3 = np.percentile(data, [25, 75])
    iqr = q3 - q1
    lower = q1 - 1.5 * iqr
    upper = q3 + 1.5 * iqr
    mask = (data < lower) | (data > upper)
    n_out = int(mask.sum())
    return {
        "n_outlier": n_out,
        "pct_outlier": 100 * n_out / len(data),
        "lower_bound": lower,
        "upper_bound": upper,
        "min_outlier": data[mask].min() if n_out > 0 else np.nan,
        "max_outlier": data[mask].max() if n_out > 0 else np.nan,
    }


# ----------------------------------------------------------------------
# PLOTTING
# ----------------------------------------------------------------------

def plot_distribution(raw_data, colname, label, unit, is_pct, output_dir):
    data = raw_data.dropna().to_numpy(dtype=float)
    if is_pct:
        data = data * 100

    # --- binning: uniform-width grid covering the "core" (non-outlier)
    # range [lower_fence, upper_fence] (Tukey, IQR*1.5). Any data beyond
    # that grid is collapsed into ONE catch-all bin per side, built with
    # exactly the SAME width as the other bins and placed right next to
    # them on the same grid (no leftover/fractional widths, no thin or
    # squeezed outlier bins).
    q1, q3 = np.percentile(data, [25, 75])
    iqr = q3 - q1
    upper_fence = q3 + 1.5 * iqr
    lower_fence = q1 - 1.5 * iqr

    core_mask = (data >= lower_fence) & (data <= upper_fence)
    core_data = data[core_mask] if core_mask.sum() > 1 else data
    width = compute_nice_bin_width(core_data)

    lo0 = np.floor(max(data.min(), lower_fence) / width) * width
    hi0 = np.ceil(min(data.max(), upper_fence) / width) * width
    if hi0 <= lo0:
        hi0 = lo0 + width
    n_bins = max(int(round((hi0 - lo0) / width)), 1)

    # safety cap on number of bins (readability)
    if n_bins > 30:
        width = nice_step(width * (n_bins / 20))
        lo0 = np.floor(max(data.min(), lower_fence) / width) * width
        hi0 = np.ceil(min(data.max(), upper_fence) / width) * width
        n_bins = max(int(round((hi0 - lo0) / width)), 1)

    edges = lo0 + np.arange(n_bins + 1) * width
    counts, edges = np.histogram(data[(data >= lo0) & (data <= hi0)], bins=edges)

    has_upper_outliers = data.max() > hi0
    has_lower_outliers = data.min() < lo0
    outlier_hi_count = int((data > hi0).sum())
    outlier_lo_count = int((data < lo0).sum())

    if has_upper_outliers:
        edges = np.append(edges, edges[-1] + width)
        counts = np.append(counts, outlier_hi_count)
    if has_lower_outliers:
        edges = np.insert(edges, 0, edges[0] - width)
        counts = np.insert(counts, 0, outlier_lo_count)

    median = np.median(data)
    mean = np.mean(data)

    # modal bin computed only among the "normal" bins (excludes outlier bins)
    normal_start = 1 if has_lower_outliers else 0
    normal_end = len(counts) - 1 if has_upper_outliers else len(counts)
    modal_idx = normal_start + int(np.argmax(counts[normal_start:normal_end]))
    modal_lo, modal_hi = edges[modal_idx], edges[modal_idx + 1]
    modal_count = counts[modal_idx]

    fig, ax = plt.subplots(figsize=(11, 7))
    centers = (edges[:-1] + edges[1:]) / 2
    bar_width_data = width * 0.92

    bars = ax.bar(centers, counts, width=bar_width_data, color="#3f7f93",
                   edgecolor="white", linewidth=0.6, align="center")

    bars[modal_idx].set_color("#e0703a")
    if has_upper_outliers:
        bars[-1].set_color("#c0392b")
    if has_lower_outliers:
        bars[0].set_color("#c0392b")

    ymax = counts.max()
    ax.set_ylim(0, ymax * 1.18)

    # IQR band (Q1-Q3): shaded area covering the middle 50% of the data,
    # drawn behind the bars
    ax.axvspan(q1, q3, color="#f4c542", alpha=0.18, zorder=0,
               label=wrap_legend_label("IQR (Q1-Q3): middle 50% of tracts"))
    ax.axvline(q1, color="#8a7000", linestyle=":", linewidth=1.2)
    ax.axvline(q3, color="#8a7000", linestyle=":", linewidth=1.2)

    # one label per bar, centered under it, showing the bin range
    # (e.g. "40,000-45,000"); outlier catch-all bins get ">X" / "<X".
    # the "%" symbol is deliberately dropped here even for percentage
    # variables - the unit is already shown in the axis label below, and
    # repeating it on every single tick just clutters the axis.
    tick_positions = list(centers)
    tick_labels = []
    for i in range(len(counts)):
        if has_lower_outliers and i == 0:
            tick_labels.append(f"<{format_number(lo0, False)}")
        elif has_upper_outliers and i == len(counts) - 1:
            tick_labels.append(f">{format_number(hi0, False)}")
        else:
            tick_labels.append(f"{format_number(edges[i], False)}-{format_number(edges[i+1], False)}")
    ax.set_xticks(tick_positions)
    shown_labels, xt_fontsize, xt_rotation, xt_ha = fit_bar_labels(
        fig, ax, tick_labels, slot_width_data=width,
        fontsize_start=18, fontsize_min=14,
        allow_rotation=True, keep_ends=True, rotate_before_thin=True)
    ax.set_xticklabels(
        shown_labels, rotation=xt_rotation, ha=xt_ha, fontsize=xt_fontsize,
        rotation_mode="anchor" if xt_rotation else None)
    if has_lower_outliers:
        ax.get_xticklabels()[0].set_color("#c0392b")
        ax.get_xticklabels()[0].set_fontweight("bold")
    if has_upper_outliers:
        ax.get_xticklabels()[-1].set_color("#c0392b")
        ax.get_xticklabels()[-1].set_fontweight("bold")

    # median line
    ax.axvline(median, color="#c0392b", linestyle="--", linewidth=1.4,
               label=wrap_legend_label(f"Median = {format_number(median, is_pct)}"))

    unit_label = "%" if is_pct else unit
    ax.set_xlabel(f"{label}" + (f" [{unit_label}]" if unit_label else ""), fontsize=18)
    ax.set_ylabel("Number of census tracts", fontsize=18)
    ax.tick_params(axis='y', labelsize=16)
    ax.set_title(f"Distribution: {label}  (n = {len(data)} tracts)",
                 fontsize=16, fontweight="bold")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    # --- count labels above each bar: prefer the largest fontsize that
    # still fits horizontally given the bin width; if even the smallest
    # allowed fontsize doesn't fit, show alternate labels (one yes, one
    # no) rather than rotating them - rotated numbers above bars are hard
    # to read at a glance.
    nonzero_bars = [(x, c) for c, x in zip(counts, centers) if c > 0]
    count_positions = [p[0] for p in nonzero_bars]
    count_values = [p[1] for p in nonzero_bars]
    count_label_strs = [str(int(c)) for c in count_values]
    shown_count_labels, cnt_fontsize, cnt_rotation, cnt_ha = fit_bar_labels(
        fig, ax, count_label_strs, slot_width_data=width,
        fontsize_start=18, fontsize_min=14,
        allow_rotation=False, keep_ends=False)
    for x, c, lab in zip(count_positions, count_values, shown_count_labels):
        if lab:
            ax.text(x, c + ymax * 0.015, lab, rotation=cnt_rotation,
                    ha=cnt_ha, va="bottom", fontsize=cnt_fontsize,
                    color="#333333")

    outlier_note = ""
    if has_upper_outliers or has_lower_outliers:
        parts = []
        if has_lower_outliers:
            parts.append(f"{outlier_lo_count} below {format_number(lo0, is_pct)}")
        if has_upper_outliers:
            parts.append(f"{outlier_hi_count} above {format_number(hi0, is_pct)}")
        outlier_note = "\n" + "Outliers (red bin): " + ", ".join(parts)

    # zero-inflation note: when a large share of cells sit exactly at 0,
    # low percentiles (Q1 and/or the median) can land on 0 too - this
    # makes that explicit instead of leaving the IQR band looking odd
    zero_share = 100 * float((data == 0).sum()) / len(data)
    zero_note = f"\nCensus tracts with value = 0: {zero_share:.1f}%" if zero_share >= 10 else ""

    stats_txt = (
        f"Mean: {format_number(mean, is_pct)}\n"
        f"Median: {format_number(median, is_pct)}\n"
        f"Q1-Q3 (IQR): {format_number(q1, is_pct)} - {format_number(q3, is_pct)}\n"
        f"Most populated bin: [{format_number(modal_lo, is_pct)} - "
        f"{format_number(modal_hi, is_pct)}]  (n={modal_count})\n"
        f"Min-Max: {format_number(data.min(), is_pct)} - "
        f"{format_number(data.max(), is_pct)}"
        f"{zero_note}"
        f"{outlier_note}"
    )

    # --- dynamic placement: put the legend + stats box in whichever top
    # corner is actually free underneath it. Three things mattered here:
    # 1) the side must be chosen by peeking at the actual bars under the
    #    box's full footprint, not just a narrow edge window - otherwise a
    #    tall bar just past that edge (e.g. the peak of the distribution)
    #    goes unnoticed and ends up under the box;
    # 2) the footprint width must be the WIDER of the legend and the stats
    #    box - the stats box (long lines like "Outliers (red bin): ...")
    #    is often wider than the legend itself, so measuring the legend
    #    alone underestimates how far the box actually reaches;
    # 3) the headroom above the bars must come from the box's real
    #    rendered height, not a fixed multiplier, or a tall box (many
    #    stats lines) can still poke into the bars below it.
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    ax_bbox_px = ax.get_window_extent(renderer=renderer)

    probe_legend = ax.legend(loc="upper left", frameon=False,
                              fontsize=LEGEND_FONTSIZE)
    probe_stats = ax.text(0.015, 0.5, stats_txt, transform=ax.transAxes,
                           fontsize=STATS_BOX_FONTSIZE, va="top", ha="left",
                           bbox=dict(boxstyle="round,pad=0.4", facecolor="white",
                                     edgecolor="#bbbbbb", alpha=0.9))
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    legend_bbox_px = probe_legend.get_window_extent(renderer=renderer)
    stats_bbox_px = probe_stats.get_window_extent(renderer=renderer)
    box_width_frac = max(legend_bbox_px.width, stats_bbox_px.width) / ax_bbox_px.width
    probe_stats.remove()

    xlim = ax.get_xlim()
    x_span = xlim[1] - xlim[0]
    edge_frac = min(box_width_frac * 1.1, 0.6)
    left_edge = xlim[0] + edge_frac * x_span
    right_edge = xlim[1] - edge_frac * x_span
    left_mask = centers <= left_edge
    right_mask = centers >= right_edge
    left_max = counts[left_mask].max() if left_mask.any() else 0
    right_max = counts[right_mask].max() if right_mask.any() else 0

    if left_max <= right_max:
        box_x, box_ha, legend_loc, local_max = 0.015, "left", "upper left", left_max
        legend = probe_legend
    else:
        box_x, box_ha, legend_loc, local_max = 0.985, "right", "upper right", right_max
        probe_legend.remove()
        legend = ax.legend(loc=legend_loc, frameon=False, fontsize=LEGEND_FONTSIZE)

    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    legend_bbox_px = legend.get_window_extent(renderer=renderer)

    # probe the stats box at its final horizontal alignment just to read
    # its rendered pixel height (position doesn't matter yet)
    probe_stats = ax.text(box_x, 0.5, stats_txt, transform=ax.transAxes,
                           fontsize=STATS_BOX_FONTSIZE, va="top", ha=box_ha,
                           bbox=dict(boxstyle="round,pad=0.4", facecolor="white",
                                     edgecolor="#bbbbbb", alpha=0.9))
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    stats_bbox_px = probe_stats.get_window_extent(renderer=renderer)
    probe_stats.remove()

    gap_px = 0.02 * ax_bbox_px.height
    box_height_px = legend_bbox_px.height + gap_px + stats_bbox_px.height
    box_fraction = box_height_px / ax_bbox_px.height

    # solve for the ylim that leaves (1 - box_fraction - margin) of the
    # vertical space free below the box, so the tallest bar in that
    # corner (local_max) stays clear of it
    needed_ylim_top = (local_max * 1.05) / max(1 - box_fraction - 0.05, 0.3)
    ylim_top = max(ax.get_ylim()[1], needed_ylim_top, counts.max() * 1.05)
    ax.set_ylim(0, ylim_top)

    # place the stats box right below the legend (re-measured after the
    # headroom update, so the gap adapts to the final layout)
    fig.canvas.draw()
    legend_bbox_px = legend.get_window_extent(renderer=fig.canvas.get_renderer())
    legend_bottom_axfrac = ax.transAxes.inverted().transform(
        (0, legend_bbox_px.y0))[1]

    ax.text(box_x, legend_bottom_axfrac - 0.02, stats_txt, transform=ax.transAxes,
            fontsize=STATS_BOX_FONTSIZE, va="top", ha=box_ha,
            bbox=dict(boxstyle="round,pad=0.4", facecolor="white",
                      edgecolor="#bbbbbb", alpha=0.9))

    fig.tight_layout()
    outpath = os.path.join(output_dir, f"hist_{colname.strip().replace(' ', '_').replace('%','pct')}.png")
    fig.savefig(outpath, dpi=600)
    plt.close(fig)
    return outpath

def plot_outlier_table(outlier_rows, output_dir):
    df = pd.DataFrame(outlier_rows)
    df = df[["Variable", "N outliers", "% outliers", "Lower bound", "Upper bound",
             "Min outlier", "Max outlier"]]

    fig, ax = plt.subplots(figsize=(13, 0.55 * len(df) + 1.4))
    ax.axis("off")

    tbl = ax.table(cellText=df.values, colLabels=df.columns,
                    cellLoc="center", loc="center")
    tbl.auto_set_font_size(False)
    tbl.set_fontsize(10)
    tbl.scale(1, 1.6)

    # header style
    for j, col in enumerate(df.columns):
        cell = tbl[0, j]
        cell.set_facecolor("#2c3e50")
        cell.set_text_props(color="white", fontweight="bold")

    # alternating row colors
    for i in range(1, len(df) + 1):
        color = "#f2f2f2" if i % 2 == 0 else "white"
        for j in range(len(df.columns)):
            tbl[i, j].set_facecolor(color)

    ax.set_title("Outlier summary by variable (Tukey rule, IQR x 1.5)",
                 fontsize=14, fontweight="bold", pad=14)

    fig.tight_layout()
    outpath = os.path.join(output_dir, "outlier_table.png")
    fig.savefig(outpath, dpi=600, bbox_inches="tight")
    plt.close(fig)
    return outpath


# ----------------------------------------------------------------------
# MAIN
# ----------------------------------------------------------------------

def main():
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    df = pd.read_excel(INPUT_XLSX, sheet_name=SHEET_NAME)

    outlier_rows = []

    for colname, (label, unit, is_pct) in VARIABILI.items():
        raw = df[colname]
        path = plot_distribution(raw, colname, label, unit, is_pct, OUTPUT_DIR)
        print(f"[OK] {label}: {path}")

        # outliers computed on the ORIGINAL data (before % conversion)
        data = raw.dropna().to_numpy(dtype=float)
        out = compute_outliers(data)
        disp = 100 if is_pct else 1
        outlier_rows.append({
            "Variable": label,
            "N outliers": out["n_outlier"],
            "% outliers": f"{out['pct_outlier']:.1f}%",
            "Lower bound": f"{format_number(out['lower_bound']*disp, is_pct)}",
            "Upper bound": f"{format_number(out['upper_bound']*disp, is_pct)}",
            "Min outlier": (format_number(out["min_outlier"]*disp, is_pct)
                            if out["n_outlier"] > 0 else "-"),
            "Max outlier": (format_number(out["max_outlier"]*disp, is_pct)
                            if out["n_outlier"] > 0 else "-"),
        })

    table_path = plot_outlier_table(outlier_rows, OUTPUT_DIR)
    print(f"[OK] Outlier table: {table_path}")
    print("\nDone. Files saved to:", os.path.abspath(OUTPUT_DIR))


if __name__ == "__main__":
    main()
