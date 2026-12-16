#!/bin/bash

uuencode=$1
if [ -d ".svn" ] ; 
then
    svn diff > $2/release.patch
    svn --verbose status > $2/full-revision-detail.txt
    echo "#include <string>" 
    echo "std::string lm_release_info =  \" \\n \\" 
    svn info  | sed s/\"/\\\\\"/g | sed s/\\\*/\\\\\*/g | sed 's/$/ \\n\\/'
    #svn diff  |  sed "s/\\\\/\\\\\\\\/" | sed s/\"/\\\\\"/g  | sed 's/$/ \\n \\/' | sed "s/\\\\\*/\\\\\\\\*/g" | sed "s/\\\\\//\\\\\\\\\//g" 
    $uuencode -m $2/release.patch release.patch | sed 's/$/ \\n\\/'
    echo "\\"
    $uuencode -m $2/full-revision-detail.txt full-revision-detail.txt | sed 's/$/ \\n\\/'
    echo "\\"
    $uuencode -m $2/CMakeCache.txt CMakeCache.txt | sed 's/$/ \\n\\/'
    echo "\";" 
fi
if [ -d ".git" ] ; 
then
    git diff > $2/release.patch
    echo "#include <string>" 
    echo "std::string lm_release_info =  \"\\n\\" 
#    hostname | sed 's/$/ \\n\\/'
#    git rev-parse --show-toplevel | sed 's/$/\\n\\/'
    branch=$(git rev-parse --abbrev-ref --verify origin)
    echo "$branch \\n\\"
    git rev-parse --verify $branch | sed 's/$/\\n\\/'
    git remote -v | sed 's/$/ \\n\\/'
    echo "\\n\\"
    $uuencode -m $2/release.patch release.patch | sed 's/$/\\n\\/'
    echo "\\"
    $uuencode -m $2/CMakeCache.txt CMakeCache.txt | sed 's/$/\\n\\/'
    echo "\";"
fi
if [ ! -d ".svn" ] && [ ! -d ".git" ] ;
then
    # source tree without version control (e.g. unpacked from an archive)
    echo "#include <string>"
    echo "std::string lm_release_info = \"no version control information (source tree without .git or .svn)\";"
fi

