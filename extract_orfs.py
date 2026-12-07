"""save ORFs as a FASTA file."""


# Biopython tools for reading/writing FASTA and building protein records
from importlib import import_module

try:
    SeqIO = import_module("Bio.SeqIO")
    Seq = import_module("Bio.Seq").Seq
    SeqRecord = import_module("Bio.SeqRecord").SeqRecord
except ModuleNotFoundError as exc:
    if exc.name == "Bio":
        raise RuntimeError(
            "Biopython is required. Install it with: python -m pip install biopython"
        ) from exc
    raise

# Set up data from files  
INPUT_FASTA = "representatives_k3.fasta"
OUTPUT_FASTA = "selected_orfs.fasta"
GENETIC_CODE = 11

# Read and store FASTA sequence and print count and length
records = list(SeqIO.parse(INPUT_FASTA, "fasta"))
print(f"all representative sequences: {len(records)}")
for rec in records:
    print(f"ID: {rec.id} | Length: {len(rec.seq)} nt")


# analyze sequences to get the longest ORF.
def get_longest_orf_protein(dna_seq, translation_table=11):
    """get longest ORF ."""
    #get longest ORF.
    strand_list = [
        ("+", dna_seq),
        ("-", dna_seq.reverse_complement()),
    ]

    best_orf = None
    max_aa_len = 0

    for strand_dir, strand_seq in strand_list:
        for frame_idx in range(3):
            translated_aa = strand_seq[frame_idx:].translate(
                table=translation_table, to_stop=False
            )
            aa_parts = str(translated_aa).split("*")

            for part in aa_parts:
                if not part:
                    continue
                if len(part) > max_aa_len:
                    max_aa_len = len(part)
                    best_orf = (strand_dir, part, frame_idx + 1)
                                   

    return best_orf

# Read longest ORF protein and save as FASTA File
protein_records = []

for rec in records:
    orf_result = get_longest_orf_protein(rec.seq, translation_table=GENETIC_CODE)

    if orf_result is not None:
        strand, aa_seq, frame = orf_result
        orf_seq = Seq(aa_seq)
        prot_rec = SeqRecord(
            orf_seq,
            id=rec.id,
            description=(
                f"strand={strand} reading_frame={frame} "
                f"aa_len={len(aa_seq)}"
            ),
        )
        protein_records.append(prot_rec)
        print(
            f"{rec.id} -> strand {strand}, "
            f"reading_frame {frame}, length {len(aa_seq)} aa"
        )

SeqIO.write(protein_records, OUTPUT_FASTA, "fasta")
print(f"Saved {len(protein_records)} translated sequences to {OUTPUT_FASTA}")