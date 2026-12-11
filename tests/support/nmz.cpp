#include "regression.hpp"
using namespace regression;
namespace {
void replace(std::string &s,const std::string &a,const std::string &b){auto p=s.find(a);require(p!=std::string::npos,"Missing substitution: "+a);s.replace(p,a.size(),b);}
}
extern "C" int test_nmz_driver(int,char **) {
    auto root=fs::current_path(),work=workspace("nmz");setenv("HAWAII_SEED","424242",1);
    std::string base=read(root/"example_configs/nmz-co-ar-300K.conf");
    replace(base,"run_nmz_co_ar","output");
    replace(base,"\"build/potv.so\"","\"ZERO\"");
    replace(base,"\"build/perm_dipole_coar.so\"","\""+(root/"build/perm_dipole_coar.so").string()+"\"");
    replace(base,"TOTAL_TRAJECTORIES = 16","TOTAL_TRAJECTORIES = 7");
    replace(base,"NITERATIONS = 4","NITERATIONS = 3");
    replace(base,"NMZ_KMAX = 30","NMZ_KMAX = 3");
    replace(base,"NMZ_LAGS = 129","NMZ_LAGS = 25");
    replace(base,"DJ = 6.12109e-6","DJ = 0.0");
    base=base.substr(0,base.find("&PROCESSING"));
    std::string processing=R"(&PROCESSING
 READ_NMZ("output/connected.nmz")
 WRITE_NMZ("roundtrip.nmz")
 NMZ_MEMORY(16)
 WRITE_NMZ("memory.txt")
 NMZ_SPECTRUM(1, 1.0, -0.2, 0.2, 31, 0.001, "finite", "matrix")
 WRITE_NMZ("spectrum.txt")
 DROP()
 DROP2()
&END
)";
    struct Case {const char *name;int ranks;bool fine,distortion;};
    for(auto test: {Case{"1",1,false,false},Case{"2",2,false,false},Case{"3",3,false,false},Case{"fine",1,true,false},Case{"distortion",1,false,true}}){
        int ranks=test.ranks;
        std::string config=base;
        if(test.fine){replace(config,"SAMPLING_TIME = 200.0","SAMPLING_TIME = 100.0");replace(config,"TORQUE_CACHE_LEN = 3","TORQUE_CACHE_LEN = 6");}
        if(test.distortion)replace(config,"DJ = 0.0","DJ = 6.12109e-6");
        auto dir=work/test.name;fs::create_directory(dir);write(dir/"input.conf",config+processing);
        require(mpi(root,dir,ranks)==0,"NMZ zero-PES driver failed: "+(dir/"run.log").string());
        auto log=read(dir/"run.log");require(log.find("attempts=7 successful=7 failed=0 unresolved=0")!=std::string::npos,"Lost rank/block remainders");
        require(read(dir/"output/connected.nmz")==read(dir/"output/roundtrip.nmz"),"NMZ file roundtrip changed metadata/arrays");
        auto spectrum=read(dir/"output/spectrum.txt"),memory=read(dir/"output/memory.txt");
        std::istringstream rows(memory);std::string line;
        while(std::getline(rows,line)) {
            if(line.empty()||line[0]=='#')continue;
            size_t e,i,j;double ar,ai,br,bi,rms;std::istringstream row(line);
            require(bool(row>>e>>i>>j>>ar>>ai>>br>>bi>>rms),"Malformed memory row");
            if(e==0&&i==j&&i>0)require(std::hypot(br,bi)<1e-5,"Free engine trajectory manufactured a significant collision rate/shift");
        }
        const auto process_input = dir / "process.conf";
        const auto invalid_input = dir / "invalid.conf";
        write(process_input,
              "&INPUT\nCALCULATION_TYPE = PROCESSING\nPROJECT_NAME = \"output\"\n&END\n" +
                  processing);
        require(process(mpi_command(root, 1, {process_input.string()}), dir, dir / "reuse.log") ==
                    0,
                "NMZ processing-only failed");
        require(read(dir / "output/spectrum.txt") == spectrum &&
                    read(dir / "output/memory.txt") == memory,
                "Processing reuse differs");
        std::string invalid = "&INPUT\nCALCULATION_TYPE = PROCESSING\n&END\n&PROCESSING\n"
                              "READ_NMZ(\"output/connected.nmz\")\nDUP()\n&END\n";
        write(invalid_input, invalid);
        require(process(mpi_command(root, 1, {invalid_input.string()}), dir, dir / "invalid.log") !=
                    0,
                "Generic DUP accepted an NMZ object");
        require(read(dir / "invalid.log").find("does not support NMZ") != std::string::npos,
                "Missing type diagnostic");

        write(dir / "bad.nmz", "HAWAII_NMZ 99 bad\n");
        replace(invalid, "output/connected.nmz", "bad.nmz");
        write(invalid_input, invalid);
        require(process(mpi_command(root, 1, {invalid_input.string()}), dir, dir / "bad.log") != 0,
                "Malformed NMZ file accepted");
    }
    auto dir=work/"unresolved";fs::create_directory(dir);std::string incomplete=base;replace(incomplete,"MAXTRAJECTORYLENGTH = 65536","MAXTRAJECTORYLENGTH = 2");write(dir/"input.conf",incomplete+processing);
    require(mpi(root,dir,2)!=0,"Unresolved trajectories accepted");require(read(dir/"run.log").find("attempts=7 successful=0 failed=0 unresolved=7")!=std::string::npos,"Unresolved attempts were resampled/lost");require(fs::exists(dir/"output/connected.nmz"),"Unresolved diagnostics not saved");require(!fs::exists(dir/"output/spectrum.txt"),"Incomplete ensemble produced a spectrum");
    require(read(dir/"run.log").find("NMZ rejected: reason=length_limit rank=")!=std::string::npos,"Missing replayable length-limit diagnostic");
    auto failed=work/"failed";fs::create_directory(failed);std::string broken=base;
    replace(broken,"\"ZERO\"","\""+(root/"build/test-support/nmz-failed-gradient.so").string()+"\"");
    write(failed/"input.conf",broken+processing);
    require(mpi(root,failed,2)!=0,"Failed CVODE steps accepted");
    require(read(failed/"run.log").find("attempts=7 successful=0 failed=7 unresolved=0")!=std::string::npos,"Failed CVODE steps were resampled or accumulated");
    require(!fs::exists(failed/"output/spectrum.txt"),"Failed ensemble produced a spectrum");
    auto invalid=work/"invalid";fs::create_directory(invalid);std::string bad=base;replace(bad," CF_FILENAME", " AVERAGE_TIME_BETWEEN_COLLISIONS = 100.0\n CF_FILENAME");write(invalid/"input.conf",bad);require(mpi(root,invalid,2)!=0,"Poisson lifetime accepted in NMZ");
    puts("NMZ: MPI counts, single rank, roundtrip, reuse, matrix, failures and type checks passed");return 0;
}
