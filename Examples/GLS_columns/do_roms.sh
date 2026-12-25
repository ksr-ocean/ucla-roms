#!/bin/bash

# usage: do_roms.sh [kato | cooling | rotating | bottom]
mpiexec -np 4 ./roms ${1:-kato}.in
