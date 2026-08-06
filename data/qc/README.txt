data/qc/ - QC fixture for the database build (read by src/emit.py)

  known_out_of_family_ecoli_16s.fasta
      One Escherichia coli 16S. The non-vacuity control for the 16S family-coherence guard.
      emit.py asserts the guard rejects it on every build, so the guard cannot silently stop
      discriminating.

The family-coherence comparator (the trusted in-family reference the guard scores each candidate
16S against) is the acquired RefSeq NR_ Lactobacillaceae 16S snapshot, part of the frozen input
(an NCBI acquisition made here, public-domain, ships with the deposit). The earlier LTP+ subset
(third-party, Living Tree Project plus) is retired to the archive. It was verified to give the
same quarantine set, the same abstentions and a byte-identical FASTA, so nothing third-party
needs bundling.
