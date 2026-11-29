from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

sequences = list(
    SeqIO.parse("data/processed/representatives.fasta", "fasta"))

#read the representatives to make sure its correct
print("Number of sequences:", len(sequences))
for record in sequences:
    print(record.id, len(record.seq))

#Forward and reverse strands created and stored
dna_strands = []
for record in sequences:
    forward = record.seq.upper()
    reverse = forward.reverse_complement()
    dna_strands.append(
        (record.id, "forward", forward))
    dna_strands.append(
        (record.id, "reverse", reverse))

#print(len(dna_strands), "\n", dna_strands) #just to check if the strands are correct

#translate the 6 reading frames
translated_frames = []
for record_id, strand, dna_seq in dna_strands:
    for frame in range(3): #3 nucleotide frames
        protein = dna_seq[frame:].translate(
            table=11,
            to_stop=False)
        translated_frames.append(
            (record_id, strand, frame, protein))

#print(len(translated_frames),print(translated_frames[0])) # check if the frames are correct
#result was 30, from 5sequences × 2 strands × 3 reading frames 

#Best ORF
best_orfs = []
for record in sequences:
    best_orf = ""
    best_strand = None
    best_frame = None
    for seq_id, strand, frame, protein in translated_frames:
        if seq_id == record.id:
            fragments = str(protein).split("*")
            longest_in_frame = max(fragments, key=len)
            if len(longest_in_frame) > len(best_orf):
                best_orf = longest_in_frame
                best_frame =  frame
                best_strand = strand
    best_orfs.append(
        (record.id, best_strand, best_frame, best_orf))

# check if the best orfs are correct
for seq_id, strand, frame, protein in best_orfs: 
    print(seq_id, strand, frame, len(protein))


#sequence analysis
aa_seq=[]
for seq_id, strand, frame, protein in best_orfs:
    aa_record = SeqRecord(
        Seq(protein),
        id=seq_id,
        description="best ORF from {} strand, frame {}".format(strand, frame),
        annotations={
            "strand": strand,
            "frame": frame }
    )

    aa_seq.append(aa_record)
print(aa_seq)

print("The number of original DNA sequences is", len(sequences))
print("The number of translated proteins is:", len(aa_seq))

#into FASTA files
SeqIO.write(aa_seq, "data/processed/translated_proteins.fasta", "fasta")
for     record in aa_seq:
    print(record.id, len(record.seq))
for record in aa_seq:
    print(record.id, "*" in str(record.seq))
    
    
for seq_id, strand, frame, protein in best_orfs:
    print(
        "Sequence:", seq_id,
        "| Strand:", strand,
        "| Frame:", frame,
        "| Protein length:", len(protein), "aa"
    )