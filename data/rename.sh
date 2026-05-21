#!/bin/bash

# Check if a filename was provided
if [ -z "$1" ]; then
    echo "Usage: $0 <filename>"
    exit 1
fi

# Use sed to add the prefix to the beginning of every line
# ^ matches the start of a line
sed -i 's|^|root://xrdstar.rcf.bnl.gov:1095/|' "$1"