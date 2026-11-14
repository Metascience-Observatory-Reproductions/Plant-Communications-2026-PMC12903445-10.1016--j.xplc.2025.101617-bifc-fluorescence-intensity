#!/bin/sh
# re-run the exploratory searches (CPU only, about 30 minutes); outputs are saved next to the scripts
export OMP_NUM_THREADS=1
python search_partial_ordered.py columns.csv > search_partial_ordered.txt
python search_uniform_grid.py ../sources/mmc2.xlsx > search_uniform_grid.txt
python search_base_noise.py ../sources/mmc2.xlsx > search_base_noise.txt
python search_base_noise_fig4.py ../sources/mmc2.xlsx > search_base_noise_fig4.txt
