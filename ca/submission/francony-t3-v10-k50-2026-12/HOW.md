Construction: row reduction by tabu search (Nurmela 2004 style moves), starting from a table array
Built from: table/arrays/CA_2628_3_50_10.txt (Aaron Dwyer, CA_Database, SCPHF (Sherwood-Martirosyan-Colbourn) fuse postop NCK), via an intermediate CA(2621;3,50,10) produced by the same search
Program: repeatedly delete the row that covers the fewest 3-tuples on its own, then repair: pick an uncovered (3 columns, tuple) interaction, try every row, set that row's cells on those columns to the tuple, keep the change that leaves the fewest uncovered interactions (tabu tenure 10-20 on changed cells). Program ca_sa.c, public at https://github.com/thibaud360/constant-weight-codes (folder ca/). Run on a 6-core Linux machine, about 2 x 30 min.
Checked with: our own exact checker (ca_check.c) and the table's ca_verify.py, both report full coverage.
AI tools used: yes
