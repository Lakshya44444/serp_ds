#!/usr/bin/env bash
set -e
mkdir -p data
git clone --depth 1 https://github.com/mathyashee/Rock-Physics.git /tmp/rock_physics_src
cp /tmp/rock_physics_src/Final_Table_RP_Props_Github.xlsx data/
rm -rf /tmp/rock_physics_src
echo "Saved data/Final_Table_RP_Props_Github.xlsx"
