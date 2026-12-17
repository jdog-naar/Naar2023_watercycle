#!/bin/bash

for ifile in `ls *.dat`

do

ls $ifile

sed -i 's/nan/NaN/g' $ifile

done
