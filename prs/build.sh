make clean
cd solvers/kissat-inc
make clean
chmod a+x configure
chmod a+x scripts/*
./configure
make -j
cd ../..
make -j
