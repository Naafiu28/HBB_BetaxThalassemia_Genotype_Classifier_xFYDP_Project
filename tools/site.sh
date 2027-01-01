#!/bin/sh
# The page as it goes online: the folder "site"
set -e
rm -rf site
cp -r web site
