// CLAS12-Specific Headers
#include "CLAS12Reaction.h"
#include "CLAS12DetectorBuilder.h"
#include "clas12defs.h"

// Core RAD Headers
#include "AnalysisManager.h"
#include "KinematicsProcElectro.h"
#include <TBenchmark.h>

void PlotDetectorData(const std::string& input_file = "my_clas12_data.hipo") {
    
    ROOT::EnableImplicitMT(4);

    using namespace rad;
    using namespace rad::consts;
    using namespace rad::consts::data_type; 
    
    using Reaction = clas12::CLAS12Reaction<RHipoDS>;
    using Processor = KinematicsProcElectro;

    // =================================================================================
    // 1. SETUP & INITIALIZATION
    // =================================================================================
    AnalysisManager<Reaction, Processor> mgr{"DetectorPlots", "events", input_file};
    mgr.SetOutputDir("out_detectors");
    
    auto& clas12_df = mgr.Reaction();
    clas12_df.SetBeamEnergy(10.6);
    clas12_df.SetupReconstructed();

    // =================================================================================
    // 2. PARTICLE CANDIDATES & COMBINATORICS
    // =================================================================================
    clas12_df.SetParticlePID(ScatEle(), 11);
    clas12_df.SetParticlePID("proton", 2212);
    clas12_df.SetParticlePID("pip",     211);
    clas12_df.SetParticlePID("pim",    -211);

    clas12_df.MakeCombinations();

    // =================================================================================
    // 3. DETECTOR REGION BUILDING
    // =================================================================================
    rad::clas12::CLAS12DetectorBuilder det_builder(clas12_df);
    det_builder.BuildAll(); // Synthesizes detector mappings and unified _Time / _Path

    mgr.AddStream(Rec());

    // =================================================================================
    // 4. KINEMATICS RECIPE (Pass 1)
    // =================================================================================
    auto topology_recipe = [](Processor& p) {
        // Protect particles from memory pruning
        p.SetBaryonParticles({"proton"});
        p.SetMesonParticles({"pip", "pim"});
        
        // Mint fundamental kinematics required by CLAS12DetectorCalculations and histograms
	// pmag is called by default
        p.ParticleTheta({ScatEle(), "proton", "pip", "pim"});
    };

    // =================================================================================
    // 5. POST-KINEMATICS TIMING HOOK (Pass 1.5)
    // =================================================================================
    auto timing_hook = [&det_builder](Processor& p) {
        // Safe to execute NOW that Pass 1 has lazily created rec_*_pmag and rec_*_e
        det_builder.Timing().SetStartTimeOption(clas12::StartTimeOption::EventBank);
        det_builder.BuildTiming();
    };

    // =================================================================================
    // 6. HISTOGRAM RECIPE (Pass 3)
    // =================================================================================
    auto histogram_recipe = [](rad::histo::Histogrammer& h) {
        
        // --- 1D EXAMPLES: Delta-Time Residuals ---
        h.Create("hPipDeltaTime", "#pi^{+} #Delta t Residual; #Delta t [ns]", 200, -5.0, 5.0, "pip_DeltaTime");
        h.Create("hPimDeltaTime", "#pi^{-} #Delta t Residual; #Delta t [ns]", 200, -5.0, 5.0, "pim_DeltaTime");
        h.Create("hProtonDeltaTime", "Proton #Delta t Residual; #Delta t [ns]", 200, -5.0, 5.0, "proton_DeltaTime");
        
        // --- 2D EXAMPLES: Momentum vs Raw Detector Regions ---
        h.Create2D("hElePvFTEnergy", "Electron: P vs FT Energy; P_{e} [GeV/c]; E_{FT} [GeV]", 
                   100, 0, 10, 100, 0, 10, 
                   ScatEle() + "_pmag", ScatEle() + "_FT_DetEnergy");
                   
        h.Create2D("hProtonPvCDTime", "Proton: P vs CD Time; P_{p} [GeV/c]; Time_{CD} [ns]", 
                   100, 0, 5, 100, 0, 50, 
                   "proton_pmag", "proton_CD_Time");
                   
        h.Create2D("hPipPvFDTime", "#pi^{+}: P vs FD Time; P_{#pi^{+}} [GeV/c]; Time_{FD} [ns]", 
                   100, 0, 6, 100, 0, 50, 
                   "pip_pmag", "pip_FD_Time");

        // --- 2D EXAMPLES: P vs Delta-Time Residuals ---
        h.Create2D("hProtonPvDeltaT", "Proton: P vs #Delta t; P [GeV/c]; #Delta t [ns]", 
                   100, 0.0, 5.0, 100, -4.0, 4.0, 
                   "proton_pmag", "proton_DeltaTime");
                   
        h.Create2D("hPipPvDeltaT", "#pi^{+}: P vs #Delta t; P [GeV/c]; #Delta t [ns]", 
                   100, 0.0, 6.0, 100, -3.0, 3.0, 
                   "pip_pmag", "pip_DeltaTime");

        h.Create2D("hPimPvDeltaT", "#pi^{-}: P vs #Delta t; P [GeV/c]; #Delta t [ns]", 
                   100, 0.0, 6.0, 100, -3.0, 3.0, 
                   "pim_pmag", "pim_DeltaTime");

        // --- 2D EXAMPLES: Theta vs Delta-Time Residuals ---
        h.Create2D("hProtonThetaVDeltaT", "Proton: #theta vs #Delta t; #theta [rad]; #Delta t [ns]", 
                   100, 0.0, 1.5, 100, -4.0, 4.0, 
                   "proton_theta", "proton_DeltaTime");
                   
        h.Create2D("hPipThetaVDeltaT", "#pi^{+}: #theta vs #Delta t; #theta [rad]; #Delta t [ns]", 
                   100, 0.0, 1.5, 100, -3.0, 3.0, 
                   "pip_theta", "pip_DeltaTime");
    };

    // =================================================================================
    // 7. EXECUTION
    // =================================================================================
    mgr.ConfigureKinematics(topology_recipe);
    mgr.ConfigurePostKinematics(timing_hook);
    mgr.ConfigureHistograms(histogram_recipe);

    std::cout << "\n=== STARTING DETECTOR PLOT ANALYSIS ===\n" << std::endl;
    gBenchmark->Start("analysis");
    mgr.Run();
    gBenchmark->Stop("analysis");
    gBenchmark->Print("analysis");
}
