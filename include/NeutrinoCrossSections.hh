#ifndef NeutrinoCrossSections_h
#define NeutrinoCrossSections_h 1

#include "globals.hh"

class NeutrinoCrossSections
{
public:
    enum CCChannel {
        kCCQE     = 0,
        kCC2p2h   = 1,
        kCCRES    = 2,
        kCCDIS    = 3,
        kCCCoh    = 4,
        kCCHyperon = 5
    };

    enum NCChannel {
        kNCEL  = 0,
        kNCRES = 1,
        kNCDIS = 2,
        kNCCoh = 3
    };

    static G4double SigmaCCQE      (G4double Enu, G4bool isAntiNu);
    static G4double SigmaCC2p2h    (G4double Enu, G4bool isAntiNu);
    static G4double SigmaCCRES     (G4double Enu, G4bool isAntiNu);
    static G4double SigmaCCDIS     (G4double Enu, G4bool isAntiNu);
    static G4double SigmaCCCoh     (G4double Enu, G4bool isAntiNu);
    static G4double SigmaCCHyperon (G4double Enu, G4bool isAntiNu);

    static G4double SigmaNCEL  (G4double Enu, G4bool isAntiNu);
    static G4double SigmaNCRES (G4double Enu, G4bool isAntiNu);
    static G4double SigmaNCDIS (G4double Enu, G4bool isAntiNu);
    static G4double SigmaNCCoh (G4double Enu, G4bool isAntiNu);

    static G4double SigmaCCTotal (G4double Enu, G4bool isAntiNu);
    static G4double SigmaNCTotal (G4double Enu, G4bool isAntiNu);

    static CCChannel SampleCCChannel (G4double Enu, G4bool isAntiNu);
    static NCChannel SampleNCChannel (G4double Enu, G4bool isAntiNu);

    static G4bool SampleIsAntiNeutrino (G4double Enu);

    static constexpr G4double kAntiNuFraction_BNB = 0.060;

    static constexpr G4double kAr40_Z = 18.0;
    static constexpr G4double kAr40_N = 22.0;
    static constexpr G4double kAr40_A = 40.0;
};

#endif
