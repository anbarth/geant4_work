#include "DetectorConstruction.hh"

#include "G4NistManager.hh"
#include "G4Material.hh"
#include "G4Element.hh"
#include "G4Box.hh"
#include "G4Tubs.hh"
#include "G4LogicalVolume.hh"
#include "G4PVPlacement.hh"
#include "G4VisAttributes.hh"
#include "G4Colour.hh"
#include "G4Exception.hh"

#include <algorithm>
#include <string>
#include <vector>

namespace {
struct MassFraction {
    const char* symbol;
    G4double percent;
};

// Builds a material from mass percentages. If the percentages do not add up to 100 they are
// normalised (with a warning), so the density you give is the density you get.
G4Material* MakeMaterial(const std::string& name, G4double density, const std::vector<MassFraction>& comp)
{
    auto* nist = G4NistManager::Instance();
    G4double total = 0.;
    for (const auto& c : comp) total += c.percent;
    if (std::abs(total - 100.) > 0.01) {
        G4ExceptionDescription ed;
        ed << "Mass percentages of " << name << " add up to " << total
           << " %, not 100 %. They are normalised to 100 % (each fraction divided by " << total / 100. << ").";
        G4Exception("DetectorConstruction::Construct", "Mat001", JustWarning, ed);
    }
    auto* mat = new G4Material(name, density, static_cast<G4int>(comp.size()));
    for (const auto& c : comp)
        mat->AddElement(nist->FindOrBuildElement(c.symbol), c.percent / total);
    return mat;
}
}  // namespace

DetectorConstruction::DetectorConstruction()
{
    // Cumulative distribution of the decay radius: weight of the ring r..r+dr is A(r) * r * dr
    if (fSourceRadius <= 0.) {
        G4Exception("DetectorConstruction", "Src001", FatalException, "fSourceRadius must be positive.");
    }
    if (fSourceProfile == SourceProfile::kTable) {
        if (fSourceTable.size() < 2) {
            G4Exception("DetectorConstruction", "Src002", FatalException,
                        "fSourceTable needs at least two points.");
        }
        for (std::size_t i = 0; i < fSourceTable.size(); ++i) {
            if (fSourceTable[i].second < 0. || (i > 0 && fSourceTable[i].first <= fSourceTable[i - 1].first)) {
                G4Exception("DetectorConstruction", "Src003", FatalException,
                            "fSourceTable: r must increase and the activities must not be negative.");
            }
        }
    }
    if (fSourceProfile == SourceProfile::kParabolic && fSourceEdgeRatio < 0.) {
        G4Exception("DetectorConstruction", "Src004", FatalException, "fSourceEdgeRatio must be >= 0.");
    }
    fSourceCdf.assign(kSourceBins + 1, 0.);
    const G4double dr = fSourceRadius / kSourceBins;
    for (G4int i = 0; i < kSourceBins; ++i) {
        const G4double rMid = (i + 0.5) * dr;
        fSourceCdf[i + 1] = fSourceCdf[i] + SourceActivity(rMid) * rMid;
    }
    if (fSourceCdf[kSourceBins] <= 0.) {
        G4Exception("DetectorConstruction", "Src005", FatalException,
                    "The source activity profile is zero everywhere inside fSourceRadius.");
    }
    for (auto& v : fSourceCdf) v /= fSourceCdf[kSourceBins];
}

G4double DetectorConstruction::SourceActivity(G4double r) const
{
    switch (fSourceProfile) {
    case SourceProfile::kParabolic: {
        const G4double x = r / fSourceRadius;
        return 1. - (1. - fSourceEdgeRatio) * x * x;
    }
    case SourceProfile::kTable: {
        if (r <= fSourceTable.front().first) return fSourceTable.front().second;
        if (r >= fSourceTable.back().first) return 0.;
        for (std::size_t i = 1; i < fSourceTable.size(); ++i) {
            if (r < fSourceTable[i].first) {
                const auto& a = fSourceTable[i - 1];
                const auto& b = fSourceTable[i];
                return a.second + (b.second - a.second) * (r - a.first) / (b.first - a.first);
            }
        }
        return 0.;
    }
    default:
        return 1.;
    }
}

G4double DetectorConstruction::SampleSourceRadius(G4double u) const
{
    // Invert the cumulative distribution; linear inside a bin (bins are ~1 um wide)
    auto it = std::upper_bound(fSourceCdf.begin(), fSourceCdf.end(), u);
    std::size_t i = (it == fSourceCdf.begin()) ? 0 : static_cast<std::size_t>(it - fSourceCdf.begin()) - 1;
    if (i >= static_cast<std::size_t>(kSourceBins)) i = kSourceBins - 1;
    const G4double lo = fSourceCdf[i], hi = fSourceCdf[i + 1];
    const G4double frac = (hi > lo) ? (u - lo) / (hi - lo) : 0.;
    return (i + std::min(1., std::max(0., frac))) * (fSourceRadius / kSourceBins);
}

G4int DetectorConstruction::GetVoxelIndex(G4double x, G4double y) const
{
    const G4int nx = GetNumVoxelsX(), ny = GetNumVoxelsY();
    const G4double lx = x - fFilmCentreX + fFilmX / 2;   // 0 .. fFilmX across the film
    const G4double ly = y - fFilmCentreY + fFilmY / 2;
    G4int ix = static_cast<G4int>(std::floor(lx / fVoxelSize));
    G4int iy = static_cast<G4int>(std::floor(ly / fVoxelSize));
    // A point exactly on the far edge belongs to the last voxel
    if (ix == nx && lx <= fFilmX + 1e-9) ix = nx - 1;
    if (iy == ny && ly <= fFilmY + 1e-9) iy = ny - 1;
    if (ix < 0 || ix >= nx || iy < 0 || iy >= ny) return -1;
    return iy * nx + ix;
}

void DetectorConstruction::GetVoxelCentre(G4int index, G4double& xRel, G4double& yRel) const
{
    const G4int nx = GetNumVoxelsX();
    xRel = -fFilmX / 2 + ((index % nx) + 0.5) * fVoxelSize;
    yRel = -fFilmY / 2 + ((index / nx) + 0.5) * fVoxelSize;
}

G4double DetectorConstruction::GetVoxelMass() const
{
    if (!fActiveLV) return 0.;
    return GetVoxelArea() * fActiveThickness * fActiveLV->GetMaterial()->GetDensity();
}

G4double DetectorConstruction::GetActiveLayerMass() const
{
    return fActiveLV ? fActiveLV->GetMass() : 0.;
}

G4VPhysicalVolume* DetectorConstruction::Construct()
{
    auto* nist = G4NistManager::Instance();

    // ---------- Materials ----------
    G4Material* air = nist->FindOrBuildMaterial("G4_AIR");
    G4Material* silver = nist->FindOrBuildMaterial("G4_Ag");
    G4Material* steel = nist->FindOrBuildMaterial("G4_STAINLESS-STEEL");
    G4Material* strontium = nist->FindOrBuildMaterial("G4_Sr");
    G4Material* water = nist->FindOrBuildMaterial("G4_WATER");

    // Radiochromic film. Mass percentages.
    // Maryam's numbers (but with H corrected)
    G4Material* activeMat = MakeMaterial("RCF_Active", 0.95 * g / cm3,
        {{"H", 8.907}, {"Li", 0.644}, {"C", 52.957}, {"N", 0.867}, {"O", 28.962},
         {"Na", 0.355}, {"Al", 6.261}, {"S", 0.496}, {"Cl", 0.548}});
    G4Material* baseMat = MakeMaterial("RCF_Base", 1.35 * g / cm3,
        {{"H", 4.2}, {"C", 62.5}, {"O", 33.3}});
    // Palmer et al -- these are atomic %. we need mass %
    //G4Material* activeMat = MakeMaterial("RCF_Active", 1.35 * g / cm3,
    //    {{"H", 57.1}, {"Li", 0.6}, {"C", 28.5}, {"N", 0.4}, {"O", 11.7},
    //     {"Na", 0.1}, {"Al", 1.4}, {"S", 0.1}, {"Cl", 0.1}});
    //G4Material* baseMat = MakeMaterial("RCF_Base", 1.35 * g / cm3,
    //        {{"H", 36.4}, {"C", 45.5}, {"O", 18.2}});

    // ---------- Checks ----------
    const G4int nx = GetNumVoxelsX(), ny = GetNumVoxelsY();
    if (fVoxelSize <= 0. || std::abs(nx * fVoxelSize - fFilmX) > 1e-6 * mm ||
        std::abs(ny * fVoxelSize - fFilmY) > 1e-6 * mm) {
        G4Exception("DetectorConstruction::Construct", "Vox001", FatalException,
                    "fFilmX and fFilmY must be whole multiples of fVoxelSize.");
    }
    if (fGap < 0.) {
        G4Exception("DetectorConstruction::Construct", "Src001", FatalException,
                    "fGap must be >= 0 (the source would overlap the film).");
    }
    if (std::hypot(fSourceX - fFilmCentreX, fSourceY - fFilmCentreY) + fSourceRadius >
        0.5 * std::min(fFilmX, fFilmY)) {
        G4Exception("DetectorConstruction::Construct", "Src002", JustWarning,
                    "The active disc of the source extends beyond the film.");
    }

    // ---------- World ----------
    // Half-lengths; large enough to hold the water slab (which hangs below the film) with a margin
    G4double worldX = std::max(100. * mm, fWaterX / 2 + 20. * mm);
    G4double worldY = std::max(100. * mm, fWaterY / 2 + 20. * mm);
    G4double worldZ = std::max(60. * mm, (fHasWater ? fWaterThickness : 0.) + 20. * mm);
    auto* solidWorld = new G4Box("World", worldX, worldY, worldZ);
    auto* logicWorld = new G4LogicalVolume(solidWorld, air, "World");
    auto* physWorld = new G4PVPlacement(nullptr, G4ThreeVector(), logicWorld,
                                        "World", nullptr, false, 0, true);
    logicWorld->SetVisAttributes(G4VisAttributes::GetInvisible());

    // ---------- Film: top base layer, active layer, bottom base layer; top of the film at z = 0 ----------
    const G4double zTopBase = -fTopBaseThickness / 2;
    const G4double zActive = -fTopBaseThickness - fActiveThickness / 2;
    const G4double zBottomBase = -fTopBaseThickness - fActiveThickness - fBaseThickness / 2;
    const G4VisAttributes baseVis(G4Colour(0.5, 0.7, 0.95, 1.0));

    auto* solidTopBase = new G4Box("BaseTop", fFilmX / 2, fFilmY / 2, fTopBaseThickness / 2);
    auto* logicTopBase = new G4LogicalVolume(solidTopBase, baseMat, "BaseTop");
    logicTopBase->SetVisAttributes(baseVis);
    new G4PVPlacement(nullptr, G4ThreeVector(fFilmCentreX, fFilmCentreY, zTopBase),
                      logicTopBase, "BaseTop", logicWorld, false, 0, true);

    auto* solidActive = new G4Box("Active", fFilmX / 2, fFilmY / 2, fActiveThickness / 2);
    fActiveLV = new G4LogicalVolume(solidActive, activeMat, "Active");
    fActiveLV->SetVisAttributes(G4VisAttributes(G4Colour(0.95, 0.6, 0.15, 1.0)));
    new G4PVPlacement(nullptr, G4ThreeVector(fFilmCentreX, fFilmCentreY, zActive),
                      fActiveLV, "Active", logicWorld, false, 0, true);

    auto* solidBottomBase = new G4Box("BaseBottom", fFilmX / 2, fFilmY / 2, fBaseThickness / 2);
    auto* logicBottomBase = new G4LogicalVolume(solidBottomBase, baseMat, "BaseBottom");
    logicBottomBase->SetVisAttributes(baseVis);
    new G4PVPlacement(nullptr, G4ThreeVector(fFilmCentreX, fFilmCentreY, zBottomBase),
                      logicBottomBase, "BaseBottom", logicWorld, false, 0, true);

    // ---------- Water slab below the film, touching the bottom base layer ----------
    if (fHasWater) {
        if (fWaterThickness <= 0. || fWaterX < fFilmX || fWaterY < fFilmY) {
            G4Exception("DetectorConstruction::Construct", "Water001", FatalException,
                        "The water slab must have a positive thickness and be at least as large as the film.");
        }
        auto* solidWater = new G4Box("Water", fWaterX / 2, fWaterY / 2, fWaterThickness / 2);
        auto* logicWater = new G4LogicalVolume(solidWater, water, "Water");
        logicWater->SetVisAttributes(G4VisAttributes(G4Colour(0.3, 0.5, 1.0, 0.15)));
        new G4PVPlacement(nullptr,
                          G4ThreeVector(fFilmCentreX, fFilmCentreY,
                                        zBottomBase - fBaseThickness / 2 - fWaterThickness / 2),
                          logicWater, "Water", logicWorld, false, 0, true);
    }

    // ---------- Sr-90 source: silver / strontium / silver stack inside a stainless-steel housing ----------
    // The housing is a steel cylinder (fSteelHousingRadius). The three discs of the stack (silver, strontium,
    // silver; touching faces) are placed inside it as daughter volumes, centred on the axis, so the steel
    // closes the stack on both faces (fSteelThicknessFilterSide below, fSteelThicknessBackingSide above) and
    // all around it (out to the housing radius). Only the strontium contains decaying nuclei (see
    // PrimaryGenerator); the silver and steel are inactive and only absorb / scatter the betas.
    struct Layer {
        const char* name;
        G4Material* material;
        G4double thickness;
        G4double radius;
        G4Colour colour;
    };
    const std::vector<Layer> stack = {
        {"SilverBottom", silver,    fSilverThickness, fSilverRadius, G4Colour(0.85, 0.85, 0.9, 1.0)},
        {"Source",       strontium, fSourceThickness, fSourceRadius, G4Colour(1.0, 0.8, 0.0, 1.0)},
        {"SilverTop",    silver,    fSilverThickness, fSilverRadius, G4Colour(0.85, 0.85, 0.9, 1.0)}};
    const std::size_t kSourceIndex = 1;

    G4double innerHeight = 0.;
    for (const auto& l : stack) innerHeight += l.thickness;
    const G4double stackHeight = fSteelThicknessFilterSide + innerHeight + fSteelThicknessBackingSide;   // housing height

    if (fSilverRadius >= fSteelHousingRadius || fSourceRadius > fSilverRadius) {
        G4Exception("DetectorConstruction::Construct", "Src003", FatalException,
                    "Need fSourceRadius <= fSilverRadius < fSteelHousingRadius.");
    }

    const G4double zStackBottom = fGap;   // bottom face of the housing is fGap above the top of the film (z = 0)
    const G4ThreeVector housingPos(fSourceX, fSourceY, zStackBottom + stackHeight / 2);
    auto* solidHousing = new G4Tubs("SteelHousing", 0., fSteelHousingRadius, stackHeight / 2, 0., 360. * deg);
    auto* logicHousing = new G4LogicalVolume(solidHousing, steel, "SteelHousing");
    logicHousing->SetVisAttributes(G4VisAttributes(G4Colour(0.45, 0.45, 0.5, 0.4)));
    new G4PVPlacement(nullptr, housingPos, logicHousing, "SteelHousing", logicWorld, false, 0, true);

    // Inner stack, local z measured from the housing centre; its bottom is fSteelThicknessFilterSide above the housing bottom
    G4double zLocal = -stackHeight / 2 + fSteelThicknessFilterSide;
    for (std::size_t i = 0; i < stack.size(); ++i) {
        const Layer& l = stack[i];
        auto* solid = new G4Tubs(l.name, 0., l.radius, l.thickness / 2, 0., 360. * deg);
        auto* logic = new G4LogicalVolume(solid, l.material, l.name);
        logic->SetVisAttributes(G4VisAttributes(l.colour));
        const G4double zCentre = zLocal + l.thickness / 2;
        new G4PVPlacement(nullptr, G4ThreeVector(0., 0., zCentre), logic, l.name, logicHousing, false, 0, true);
        if (i == kSourceIndex) fSourceCentre = housingPos + G4ThreeVector(0., 0., zCentre);
        zLocal += l.thickness;
    }

    // Spectrum plane: outer face of the steel housing on the chosen side, moved by fSpectrumPlaneOffset
    // away from the source. The target (film) is below the stack here.
    if (fSpectrumTargetSide) {
        fSpectrumDirection = -1;
        fSpectrumPlaneZ = zStackBottom - fSpectrumPlaneOffset;
    } else {
        fSpectrumDirection = +1;
        fSpectrumPlaneZ = zStackBottom + stackHeight + fSpectrumPlaneOffset;
    }

    return physWorld;
}
