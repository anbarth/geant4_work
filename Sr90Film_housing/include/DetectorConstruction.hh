#ifndef DetectorConstruction_hh
#define DetectorConstruction_hh

#include "G4VUserDetectorConstruction.hh"
#include "G4ThreeVector.hh"
#include "G4SystemOfUnits.hh"
#include <cmath>
#include <utility>
#include <vector>

class G4LogicalVolume;
class G4VPhysicalVolume;

// Geometry: a three-layer radiochromic film in air, centred on the z axis, the active layer
// sandwiched between two base layers (top of the stack at z = 0):
//   top base layer      (z from -fTopBaseThickness to 0)
//   active layer        (below it)
//   bottom base layer   (below the active layer)
// Below the film there is optionally a slab of water (fHasWater), in contact with the bottom base layer.
// A Sr-90/Y-90 applicator sits on top with its window facing down (-z), fGap above the top base
// layer (fGap = 0: window in direct contact with the film).
// Dose is scored in voxels of the ACTIVE layer: fVoxelSize x fVoxelSize in x and y, and the whole
// thickness of the layer in z. Voxel (ix, iy) has index iy*nx + ix, ix along +x, iy along +y.
class DetectorConstruction : public G4VUserDetectorConstruction
{
public:
    DetectorConstruction();
    ~DetectorConstruction() override = default;

    G4VPhysicalVolume* Construct() override;

    G4bool IsActiveLayer(const G4LogicalVolume* lv) const { return lv == fActiveLV; }

    // ---- voxel grid over the active layer ----
    G4int GetNumVoxelsX() const { return static_cast<G4int>(std::lround(fFilmX / fVoxelSize)); }
    G4int GetNumVoxelsY() const { return static_cast<G4int>(std::lround(fFilmY / fVoxelSize)); }
    G4int GetNumVoxels() const { return GetNumVoxelsX() * GetNumVoxelsY(); }
    G4double GetVoxelSize() const { return fVoxelSize; }
    G4double GetVoxelArea() const { return fVoxelSize * fVoxelSize; }
    G4double GetActiveThickness() const { return fActiveThickness; }

    // Voxel containing the point (x, y) (global coordinates); -1 if outside the film
    G4int GetVoxelIndex(G4double x, G4double y) const;
    // Centre of a voxel relative to the centre of the film (what voxel_dose.csv contains)
    void GetVoxelCentre(G4int index, G4double& xRel, G4double& yRel) const;

    G4double GetVoxelMass() const;          // mass of one voxel of the active layer
    G4double GetActiveLayerMass() const;    // mass of the whole active layer

    // Active disc of the source (for primary generation)
    G4double GetSourceRadius() const { return fSourceRadius; }
    G4double GetSourceThickness() const { return fSourceThickness; }
    G4ThreeVector GetSourceCentre() const { return fSourceCentre; }

    // Radius at which a decay is placed, for a uniform random number u in [0,1), following the radial
    // activity profile chosen below (see fSourceProfile). Thread-safe: the tables are read-only.
    G4double SampleSourceRadius(G4double u) const;

    // ---- Electron spectrum in a plane near the steel filter ----
    // Electrons crossing the plane (a disc of radius fSpectrumRadius around the source axis, perpendicular
    // to z) in the direction away from the source are histogrammed by kinetic energy. The plane is
    // virtual: it is not a volume, so it can be put anywhere, also inside other materials.
    G4double GetSpectrumPlaneZ() const { return fSpectrumPlaneZ; }
    G4int GetSpectrumDirection() const { return fSpectrumDirection; }   // +1: electrons moving to +z are counted
    G4double GetSpectrumRadius() const { return fSpectrumRadius; }
    G4int GetNumSpectrumBins() const { return static_cast<G4int>(std::lround(fSpectrumEmax / fSpectrumBinWidth)); }
    G4double GetSpectrumBinWidth() const { return fSpectrumBinWidth; }

private:
    // ---- Edit these to change the setup ----
    // Film (both layers have the same footprint)
    G4double fFilmX = 25.0 * mm;
    G4double fFilmY = 25.0 * mm;
    G4double fTopBaseThickness = 0.025 * mm;  // base layer above the active layer (facing the source)
    G4double fActiveThickness = 0.025 * mm;   // middle layer
    G4double fBaseThickness = 0.025 * mm;     // base layer below the active layer
    G4double fFilmCentreX = 0.0 * mm;         // film centre in x, y (z: top of the film is at z = 0)
    G4double fFilmCentreY = 0.0 * mm;

    // Water slab below the film, on the side opposite the source (backscatter / phantom)
    G4bool fHasWater = true;
    G4double fWaterThickness = 50.0 * mm;
    G4double fWaterX = 100.0 * mm;            // lateral size, centred under the film
    G4double fWaterY = 100.0 * mm;

    // Voxels in the active layer. fFilmX and fFilmY must be whole multiples of fVoxelSize.
    G4double fVoxelSize = 0.5 * mm;

    // Source: strontium disc between two silver discs, all inside a stainless-steel housing cylinder
    G4double fSourceRadius = 4.1 * mm;       // strontium disc radius
    G4double fSourceThickness = 1.2 * um;    // strontium disc thickness

    // Radial distribution of the activity inside the strontium disc (r = 0 .. fSourceRadius).
    // Only the shape matters; it is normalised automatically. The activity is uniform in z and phi.
    //   kUniform  : equal activity per unit area (what the simulation used before)
    //   kParabolic: A(r) = 1 - (1 - fSourceEdgeRatio) * (r/R)^2, i.e. peaked at the centre.
    //               fSourceEdgeRatio = activity per area at the edge / at the centre
    //               (1 = uniform, 0.5 = half as much at the edge, 0 = falls to zero at the edge)
    //   kTable    : piecewise-linear through fSourceTable = {r, relative activity per area} points,
    //               r in increasing order. Below the first r the first value is used; beyond the
    //               last r the activity is zero (use this for a soft edge or a smaller active radius).
    enum class SourceProfile { kUniform, kParabolic, kTable };
    SourceProfile fSourceProfile = SourceProfile::kUniform;
    G4double fSourceEdgeRatio = 0.5;
    std::vector<std::pair<G4double, G4double>> fSourceTable = {
        {0.0 * mm, 1.00}, {2.0 * mm, 0.95}, {3.5 * mm, 0.70}, {4.1 * mm, 0.40}, {4.5 * mm, 0.0}};
    G4double fSilverThickness = 50.0 * um;   // each of the two silver discs
    // Stainless-steel housing around the silver/strontium/silver stack. Its height is
    // fSteelThicknessFilterSide + 2*fSilverThickness + fSourceThickness + fSteelThicknessBackingSide = 201.2 um
    G4double fSteelHousingRadius = 8.2 * mm;
    G4double fSteelThicknessFilterSide =  50.0 * um;    // steel between the silver and the film side of the housing
    G4double fSteelThicknessBackingSide =  50.0 * um;   // steel on the far side

    // Spectrum of the electrons crossing a plane next to the steel filter
    G4bool fSpectrumTargetSide = true;       // true: the side of the source facing the target (what reaches it),
                                             // false: the far side
    G4double fSpectrumPlaneOffset = 0.0 * um; // distance of the plane from the outer face of the steel on that
                                             // side; positive = further from the source, negative = inside the steel
    G4double fSpectrumRadius = 10.0 * mm;     // radius of the plane, centred on the source axis
    G4double fSpectrumEmax = 2.5 * MeV;      // Y-90 end point is 2.28 MeV; higher energies go in an overflow bin
    G4double fSpectrumBinWidth = 5.0 * keV;
    G4double fSilverRadius = 4.1 * mm;       // radius of the two silver discs
    G4double fGap = 0.0 * mm;                // bottom of the source stack to top of the film (0 = in contact)
    G4double fSourceX = 0.0 * mm;            // lateral offset of the source from the z axis
    G4double fSourceY = 0.0 * mm;
    // ----------------------------------------

    G4LogicalVolume* fActiveLV = nullptr;
    G4ThreeVector fSourceCentre;

    G4double SourceActivity(G4double r) const;   // relative activity per unit area at radius r
    std::vector<G4double> fSourceCdf;            // cumulative distribution of r (kSourceBins + 1 points)
    static constexpr G4int kSourceBins = 4000;
    G4double fSpectrumPlaneZ = 0.;          // set in Construct
    G4int fSpectrumDirection = 1;
};

#endif
