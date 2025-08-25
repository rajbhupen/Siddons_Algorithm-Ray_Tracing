ROOT_LIBS = -L/home/ehep23/ehep/root/install/lib -lGui -lCore -lImt -lRIO -lNet -lHist -lGraf -lGraf3d -lGpad -lROOTVecOps -lTree -lTreePlayer -lRint -lPostscript -lMatrix -lPhysics -lMathCore -lThread -lMultiProc -lROOTDataFrame -Wl,-rpath,/home/ehep23/ehep/root/install/lib -pthread -lm -ldl -rdynamic

ROOT_INC  = -I/home/ehep23/ehep/root/install/include


# Target
test_siddon: test_siddon.C Siddons.cc Siddons.h
	g++ -Wall -g -pthread -std=c++17 -m64 $(ROOT_INC) -o test_siddon test_siddon.C Siddons.cc $(ROOT_LIBS)

standalonePET: standalonePET.C Siddons.cc Siddons.h
	g++ -Wall -g -pthread -std=c++17 -m64 $(ROOT_INC) -o standalonePET standalonePET.C Siddons.cc $(ROOT_LIBS)



# Clean build
clean:
	rm -f standalonePET test_siddon *.o 
