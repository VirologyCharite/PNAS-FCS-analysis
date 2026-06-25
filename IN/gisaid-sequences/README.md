# GISAID sequences

Go to [GISAID](https://gisaid.org), create an account (if you don't have
one), log in, and click on 'Downloads' in the EpiCov section. There you need
to download two compressed archives, the `FASTA` and the `Metadata`. The
files in these archives can be extracted with the `J` flag to tar:

```sh
$ tar xvJf filename.tar.xz
```

The uncompression of the FASTA archive will take some time (20 mins on my
powerful MacBook Pro) and the resulting FASTA will occupy 0.5 TB.

In this directory you will need to have files named `sequences.fasta` (from
the FASTA archive) and `metadata.tsv` (from the metadata archive).

## Version

The sequences and metadata from which the results in the paper were
obtained were downloaded from GISAID on September 28, 2025.
