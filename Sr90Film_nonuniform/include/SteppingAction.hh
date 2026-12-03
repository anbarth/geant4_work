#ifndef SteppingAction_hh
#define SteppingAction_hh

#include "G4UserSteppingAction.hh"

class EventAction;
class DetectorConstruction;

// Adds up the energy deposited in the active layer of the film, voxel by voxel,
// and histograms the electrons crossing the spectrum plane
class SteppingAction : public G4UserSteppingAction
{
public:
    SteppingAction(const DetectorConstruction* det, EventAction* evt);
    ~SteppingAction() override = default;

    void UserSteppingAction(const G4Step*) override;

private:
    const DetectorConstruction* fDetector;
    EventAction* fEventAction;
};

#endif
