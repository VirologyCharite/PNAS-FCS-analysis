#!/usr/bin/env python3

# This code was written by Claude.

import sys
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main():
    # --- Output file ---
    output_file = sys.argv[1] if len(sys.argv) > 1 else "alignment.png"

    # --- Sequences: (label, nucleotides, amino_acids) ---
    sequences = [
        ("MERS-EMC", "CGCAGUGUGCGC", "RSVR"),
        ("MERS-MA30", "CGCCGUGUGCGC", "RRVR"),
        ("Wuhan", "CGGCGGGCACGU", "RRAR"),
    ]

    # --- Color mappings (change these to adjust colors) ---
    nucleotide_colors = {
        "A": "#E74C3C",  # red
        "U": "#27AE60",  # green
        "G": "#F39C12",  # orange
        "C": "#2980B9",  # blue
    }

    amino_acid_colors = {
        # Positively charged
        "R": "#C0392B",  # dark red / crimson
        "K": "#C0392B",
        "H": "#884EA0",  # purple
        # Negatively charged
        "D": "#2980B9",
        "E": "#2980B9",
        # Polar uncharged
        "S": "#148F77",  # dark teal (distinct from T nucleotide green)
        "T": "#27AE60",
        "N": "#27AE60",
        "Q": "#27AE60",
        # Nonpolar
        "A": "#7F8C8D",
        "V": "#7F8C8D",
        "L": "#7F8C8D",
        "I": "#7F8C8D",
        "P": "#7F8C8D",
        "M": "#7F8C8D",
        "F": "#7F8C8D",
        "W": "#7F8C8D",
        "G": "#7F8C8D",
        # Aromatic / special
        "Y": "#8E44AD",
        "C": "#F1C40F",
    }

    fontsize_nuc = 8
    fontsize_aa = 7
    fontsize_label = 9

    # --- Layout parameters ---
    n_nuc = 12
    n_codons = 4
    codon_size = 3

    col_width = 0.24  # inches per nucleotide column
    hpad = 0.07  # equal horizontal padding: left of label and right of sequences

    label_padding = 0.12  # gap between right edge of longest label and sequence start

    # Vertical layout: each sequence occupies one equal-height band.
    # Within each band, nuc row sits vpad from the top and aa row vpad from the bottom.
    # nuc_aa_gap controls the distance between the two rows' centres.
    nuc_aa_gap = 0.18  # inches between nuc centre and aa centre
    vpad = 0.13  # inches of space above nuc and below aa within each band
    band_height = nuc_aa_gap + 2 * vpad  # total height of one sequence band

    # --- Measure actual label widths using the real figure's renderer ---
    # Create with a generous label_area first, then resize after measuring.
    _label_area_init = 2.0
    seq_x0 = hpad + _label_area_init
    fig_width = seq_x0 + n_nuc * col_width + hpad
    fig_height = len(sequences) * band_height

    fig, ax = plt.subplots(figsize=(fig_width, fig_height))
    ax.set_xlim(0, fig_width)
    ax.set_ylim(0, fig_height)

    _renderer = fig.canvas.get_renderer()
    max_label_right = 0  # rightmost edge of any label, in data (inch) coords
    for name, _, _ in sequences:
        _t = ax.text(
            hpad, fig_height / 2, name, fontsize=fontsize_label, fontfamily="monospace"
        )
        _bb = _t.get_window_extent(renderer=_renderer)
        _x_right = ax.transData.inverted().transform((_bb.x1, 0))[0]
        max_label_right = max(max_label_right, _x_right)
        _t.remove()

    # Recompute layout with the true measured label width
    seq_x0 = max_label_right + label_padding
    fig_width = seq_x0 + n_nuc * col_width + hpad
    fig.set_size_inches(fig_width, fig_height)
    ax.set_xlim(0, fig_width)
    ax.set_xlim(0, fig_width)
    ax.set_ylim(0, fig_height)
    ax.axis("off")
    fig.patch.set_facecolor("white")
    ax.set_facecolor("white")

    for i, (name, nucleotides, amino_acids) in enumerate(sequences):
        # band_bottom is the y coordinate of the lower edge of this band
        band_bottom = fig_height - (i + 1) * band_height
        nuc_y = band_bottom + band_height - vpad  # near top of band
        aa_y = band_bottom + vpad  # near bottom of band

        # Name label, left-justified, vertically centred in the band
        ax.text(
            hpad,
            band_bottom + band_height / 2,
            name,
            ha="left",
            va="center",
            fontsize=fontsize_label,
            fontfamily="monospace",
            color="black",
        )

        # Nucleotide letters
        for j, nuc in enumerate(nucleotides):
            x = seq_x0 + (j + 0.5) * col_width
            color = nucleotide_colors.get(nuc, "black")
            ax.text(
                x,
                nuc_y,
                nuc,
                ha="center",
                va="center",
                fontsize=fontsize_nuc,
                fontfamily="monospace",
                color=color,
            )

        # Amino acid letters, each centred under its codon
        for j, aa in enumerate(amino_acids):
            x = seq_x0 + (j * codon_size + codon_size / 2) * col_width
            color = amino_acid_colors.get(aa, "black")
            ax.text(
                x,
                aa_y,
                aa,
                ha="center",
                va="center",
                fontsize=fontsize_aa,
                fontfamily="monospace",
                color=color,
            )

    # Light-gray vertical lines between codons (full figure height)
    for k in range(0, n_codons):
        x = seq_x0 + k * codon_size * col_width  # k=0 gives the label/sequence divider
        ax.axvline(x=x, color="lightgray", linewidth=0.75, zorder=0)

    # Darker horizontal lines between sequences (sequence area only)
    for i in range(1, len(sequences)):
        y = fig_height - i * band_height
        ax.hlines(
            y,
            seq_x0,
            seq_x0 + n_nuc * col_width,
            color="#AAAAAA",
            linewidth=0.75,
            zorder=1,
        )

    # Border around the sequence table only (no border around labels)
    border = plt.Rectangle(
        (seq_x0, 0),
        n_nuc * col_width,
        fig_height,
        linewidth=0.75,
        edgecolor="#AAAAAA",
        facecolor="none",
        transform=ax.transData,
        clip_on=False,
    )
    ax.add_patch(border)

    plt.savefig(output_file, dpi=150, bbox_inches="tight", facecolor="white")
    print(f"Saved {output_file}")


if __name__ == "__main__":
    main()
