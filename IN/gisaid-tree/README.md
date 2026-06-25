# GISAID tree

In this directory you'll need two files `global.tree` and `metadata.csv`.

To get them, go to [GISAID](https://gisaid.org), create an account (if you
don't have one), log in, and click on 'Audacity'. On tree page that appears,
scroll to the bottom and on the right click on 'DOWNLOAD TREE'.

That will get you a `*.tar.x` archive that you can uncompress via

```sh
$ tar xvJf filename.tar.xz
```

resulting in a directory with the above-named files in it. Either move the
two files into this directory or make symbolic links to them from here.

## Version

The phylogenetic tree and metadata from which the results in the paper
were obtained were downloaded from GISAID on September 19, 2025.
