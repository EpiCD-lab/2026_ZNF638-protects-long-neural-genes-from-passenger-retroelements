# Plot motif hits on sequences aligned to a consensus:
# Inputs:
#   - aligned fasta with the consensus as FIRST record (e.g. MAFFT --add --keeplength)
#   - motif table (.tsv) with columns sequence_name, start, stop, strand, matched_sequence,
#     where start/stop are 1-based positions within each ungapped sequence and
#     sequence_name matches the fasta record ID
#   - optional: FIMO results on the consensus itself (.tsv)

import matplotlib.pyplot as plt
import pandas as pd
from Bio import SeqIO

# Set global variables:
ALIGNED_FASTA = ""
MOTIFS_TSV = ""
CONSENSUS_FIMO_TSV = None   # None = skip
OUTPUT_IMAGE = "motif_plot_on_consensus.pdf"

ALLOWED_MATCHES = None      # matched sequences to keep, e.g. ("ACGTAC", "ACGTAG"); None = keep all
CONSENSUS_NAME = "L1"       # used in the x-axis label
PLOT_TITLE = ""

SHOW_CONSENSUS = True       # show the consensus as a reference row
SHOW_SEQ_NAMES = True       # False hides the y-axis sequence names


def build_position_map(aligned_seq):
    """1-based ungapped position -> 1-based alignment column for a gapped sequence string."""
    mapping = {}
    ungapped_pos = 0
    for aln_pos, char in enumerate(str(aligned_seq), start=1):
        if char != "-":
            ungapped_pos += 1
            mapping[ungapped_pos] = aln_pos
    return mapping


def load_motifs(tsv, allowed_matches=None, comment=None):
    motifs = pd.read_csv(tsv, sep="\t", comment=comment)
    motifs = motifs.rename(columns={"stop": "end"})
    if allowed_matches:
        allowed_upper = {m.upper() for m in allowed_matches}
        motifs = motifs[motifs["matched_sequence"].str.upper().isin(allowed_upper)]
    return motifs


def split_into_segments(columns):
    """Group sorted alignment columns into contiguous runs, so gaps are not filled in."""
    segments = []
    seg_start = prev = columns[0]
    for col in columns[1:]:
        if col != prev + 1:
            segments.append((seg_start, prev))
            seg_start = col
        prev = col
    segments.append((seg_start, prev))
    return segments


def plot_motifs_on_alignment(
    aligned_fasta,
    motifs_tsv,
    consensus_fimo_tsv=None,
    output_image="motif_plot_on_consensus.pdf",
    allowed_matches=None,
    consensus_name="L1",
    title="",
    show_consensus=True,
    show_seq_names=True,
):
    all_records = list(SeqIO.parse(aligned_fasta, "fasta"))
    consensus_record = all_records[0]
    aln_len = len(consensus_record.seq)

    pos_maps = {r.id: build_position_map(r.seq) for r in all_records}

    # sort sequences by alignment start position
    seq_records = sorted(
        all_records[1:],
        key=lambda r: min(pos_maps[r.id].values(), default=aln_len + 1),
    )

    motifs = load_motifs(motifs_tsv, allowed_matches)

    if consensus_fimo_tsv:
        cons_motifs = load_motifs(consensus_fimo_tsv, allowed_matches, comment="#")
        cons_motifs = cons_motifs.assign(sequence_name=consensus_record.id)
        motifs = pd.concat([motifs, cons_motifs], ignore_index=True)

    rows = ([consensus_record] if show_consensus else []) + seq_records
    n_rows = len(rows)

    fig, ax = plt.subplots(figsize=(7, 7))
    ax.set_box_aspect(1)

    strand_colors = {"+": "tab:blue", "-": "tab:red"}
    strand_labels = {"+": "+ strand", "-": "- strand"}

    yticks, yticklabels = [], []

    for row_idx, record in enumerate(rows):
        y = n_rows - row_idx
        yticks.append(y)
        is_consensus = show_consensus and row_idx == 0
        yticklabels.append(f"{record.id} (consensus)" if is_consensus else record.id)

        pos_map = pos_maps[record.id]

        if pos_map:
            ax.hlines(
                y=y, xmin=min(pos_map.values()), xmax=max(pos_map.values()),
                colors="black" if is_consensus else "dimgray",
                linewidth=1 if is_consensus else 0.6,
                zorder=1.5,
            )

        for _, hit in motifs[motifs["sequence_name"] == record.id].iterrows():
            # skip hits outside the ungapped sequence range
            if hit["start"] not in pos_map or hit["end"] not in pos_map:
                continue

            strand = hit.get("strand", "+")
            aln_cols = [pos_map[p] for p in range(hit["start"], hit["end"] + 1)]

            for seg_start, seg_end in split_into_segments(aln_cols):
                ax.fill_between(
                    [seg_start, seg_end],
                    y - 0.25,
                    y + 0.25,
                    color=strand_colors.get(strand, "gray"),
                    alpha=0.9,
                    zorder=2,
                    label=strand_labels.get(strand, strand),
                )

    ax.set_xlim(0, aln_len)
    ax.set_ylim(0, n_rows + 1)
    ax.set_yticks(yticks)
    ax.set_yticklabels(yticklabels if show_seq_names else [], fontsize=2)
    ax.set_xlabel(f"Position along {consensus_name} consensus (bp)", fontsize=6)
    ax.set_title(title, fontsize=7)

    handles, labels = ax.get_legend_handles_labels()
    by_label = dict(zip(labels, handles))
    ax.legend(by_label.values(), by_label.keys(),
              loc="upper center", bbox_to_anchor=(0.5, -0.08),
              ncol=2, fontsize=5, frameon=False, handlelength=1, handletextpad=0.4)

    plt.tight_layout()
    plt.savefig(output_image, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    plot_motifs_on_alignment(
        ALIGNED_FASTA,
        MOTIFS_TSV,
        consensus_fimo_tsv=CONSENSUS_FIMO_TSV,
        output_image=OUTPUT_IMAGE,
        allowed_matches=ALLOWED_MATCHES,
        consensus_name=CONSENSUS_NAME,
        title=PLOT_TITLE,
        show_consensus=SHOW_CONSENSUS,
        show_seq_names=SHOW_SEQ_NAMES,
    )