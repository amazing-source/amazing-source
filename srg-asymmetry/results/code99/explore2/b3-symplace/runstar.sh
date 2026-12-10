#!/bin/bash
# usage: runstar.sh cfgfile P nodelimit out
export RIGID_SUB=star:$2
nice -n15 timeout 880 ./rigidity $1 22 0 $3 2>/dev/null > $4
