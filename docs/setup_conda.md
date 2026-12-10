# setup conda

we recommend miniforge but without automatic shell activation, so no conda initialize

```
wget https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
bash Miniforge3-Linux-x86_64.sh -b
```

## bioconda

we additionally need to setup bioconda

```
source ~/miniforge3/bin/activate
conda config --add channels bioconda
conda config --add channels conda-forge
conda config --set channel_priority strict
```


## custom conda packages

some pipeline variations also depend on a additional custom conda package thats not yet on conda repos.

see setup_resequenza.md for the details
