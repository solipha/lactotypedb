#!/usr/bin/env python
"""Build the Lactobacillaceae-restricted RefSeq 16S database for stackebrandtcurves.

stackebrandtcurves' RefSeq.load() reads a RefSeq `assembly_summary.txt`, then (if no
16S DB exists yet) downloads `_rna_from_genomic.fna.gz` for every assembly listed and
extracts the full-length 16S genes into `refseq_16S.fasta`. Feeding the full RefSeq
bacteria summary is infeasible (~2.5M genomes), so the summary passed in is restricted to the
family Lactobacillaceae (taxid 33958, 11,655 RefSeq genomes) instead. This is sound:
the >=90%-16S neighbours of a Lactobacillaceae seed are ~entirely Lactobacillaceae, so
the within-family species-boundary calibration loses nothing by scoping to the family.

Trailing slashes in the summary's ftp_path column (current NCBI format) must be stripped
first (done when the restricted summary is built) or basename() returns '' and every URL
404s. Per-assembly failures (un-annotated genome with no _rna_from_genomic) are tolerated
and skipped by the patched collect_seqs. Resumable: cached RNA files are reused on rerun.
"""
import os
import sys
from stackebrandtcurves.refseq import RefSeq

import paths

DEFAULT_DIR = os.path.join(paths.REFSEQ_CACHE, "refseq_data")


def main():
    data_dir = sys.argv[1] if len(sys.argv) > 1 else DEFAULT_DIR
    db = RefSeq(data_dir, max_n=5)
    db.load()
    n_seqs = len(db.seqs)
    n_acc = sum(1 for a in db.accession_seqids if db.accession_seqids[a])
    sys.stderr.write(
        "[build_db] DONE: {0} full-length 16S seqs from {1} assemblies "
        "(of {2} in summary)\n".format(n_seqs, n_acc, len(db.assemblies)))


if __name__ == "__main__":
    main()
