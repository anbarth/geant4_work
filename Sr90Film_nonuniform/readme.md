Simulation to measure the electron spectrum exiting the Sr90 source and the dose to EBT-XD film with water backing.
Non-uniform activity can be specified in DetectorConstruction.hh

Simulation runs:

12/2/2026 
    parabolic_05
        1e6 particle histories
        SourceProfile fSourceProfile = SourceProfile::kParabolic;
        G4double fSourceEdgeRatio = 0.5;
    parabolic_075
        1e6 particle histories
        SourceProfile fSourceProfile = SourceProfile::kParabolic;
        G4double fSourceEdgeRatio = 0.75;
    parabolic_0
        1e6 particle histories
        SourceProfile fSourceProfile = SourceProfile::kParabolic;
        G4double fSourceEdgeRatio = 0.0;
    parabolic_1
        1e6 particle histories
        SourceProfile fSourceProfile = SourceProfile::kParabolic;
        G4double fSourceEdgeRatio = 1.0; // equivalent to uniform distribution
