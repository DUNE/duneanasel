#pragma once

#include "duneanaobj/StandardRecord/StandardRecord.h"

namespace ana::numucc0pi {

//enumerates the interaction type
enum TruthInteractionType {
    kNuMuCC0PiFV_ArgTarg = 0,
    kNuMuCCnPiFV = 1,
    kNuMu_NuMuBarCCincOOFV = 2,
    kNCinc       = 3,
    kNuMuBarCCincFV = 4,
    kNuECCinc    = 5,
    kNuEBarCCinc = 6,
    kNoMatch     = 7,
    kUncatagorisable = 8,
    kNuMuCC0PiFV_NONArgTarg = 9,
    kNTypes = 10

};

std::string TruthInteractionTypeToString(TruthInteractionType tit){
    switch(tit){
        case kNuMuCC0PiFV_ArgTarg: return "NuMuCC0Pi_Ar_FV";
        case kNuMuCCnPiFV: return "NuMuCCnPiFV";
        case kNuMu_NuMuBarCCincOOFV: return "NuMu_NuMuBarCCincOOFV";
        case kNCinc: return "NCinc";
        case kNuMuBarCCincFV: return "NuMuBarCCincFV";
        case kNuECCinc: return "NuECCinc";
        case kNuEBarCCinc: return "NuEBarCCinc";
        case kNoMatch: return "NoMatch";
        case kUncatagorisable: return "Uncatagorisable";
        case kNuMuCC0PiFV_NONArgTarg: return "kNuMuCC0Pi_NONAr_FV";
        default: return "Unknown";
    }
}
std::string TruthInteractionTypeToString(int tit){
    return TruthInteractionTypeToString(TruthInteractionType(tit));
}

//Returns a true interaction's interaction type
inline int TruthInteractionChecker(const caf::SRTrueInteraction* truthInt,
  std::function<bool(const caf::SRTrueInteraction*)> const &InFVTrue){
    if (!truthInt)
            return kNoMatch;

        // ------------------
        //basic truth info
        //-------------------

        const int nupdg = truthInt->pdg;
        const bool nu_iscc = truthInt->iscc;

        const bool inFV =
                InFVTrue(truthInt);


        const bool zeroPi = (truthInt->npip == 0 && truthInt->npim == 0 && truthInt->npi0 == 0);

        //const bool hasLongMuon = PrimaryTrueMuonHasMinimumTrackLength(truthInt);

        const bool nPi = (truthInt->npip > 0 || truthInt->npim > 0 || truthInt->npi0 > 0);

        const bool Is_Arg = truthInt->targetPDG == 1000180400;

        //------------------------------
        //NC check.
        //------------------------------

        if (!nu_iscc) {
            return kNCinc;
        }

        //------------------------------
        // nu_mu CC check
        //------------------------------

        else if (nupdg == 14) {


                //nu_mu CC interaction outside the FV

                //ALTERNATIVE FOR Nu_muCCINC selection, no pion selection happening here
                /*
                if(!inFV){
                    return kNuMu_NuMuBarCCincOOFV);
                }
                else{
                // nu_mu CC 0Pi with a truth muon track >= 20 cm AND particles contained/ muons DS
            //else if(zeroPi ){
                    // Split based on whether the struck target is Argon-40 or not
                    if (Is_Arg) {
                        return kNuMuCC0PiFV_ArgTarg);
                    } else {
                        return kNuMuCC0PiFV_NONArgTarg);
                    }
                }
                */

                //nu_mu CC interaction outside the FV

            if(!inFV ){
                return kNuMu_NuMuBarCCincOOFV;
            }

            // nu_mu CC 0Pi with a truth muon track >= 20 cm AND particles contained/ muons DS
            else if(zeroPi ){
            // Split based on whether the struck target is Argon-40 or not
                if (Is_Arg) {
                    return kNuMuCC0PiFV_ArgTarg;
                } else {
                    return kNuMuCC0PiFV_NONArgTarg;
                }
            }
            //nu_mu CC with at least one pions
            else if(nPi){
                return  kNuMuCCnPiFV;
            }
            else {
                //nu_mu CC in FV by not nPi
                // //this catches 0Pi as well as anything unusual
                return kUncatagorisable;}
        }


            /*
                //nu_mu CC with at least one pions
                else if(nPi){

                    return  kNuMuCCnPiFV);
                }

                else {
                    //nu_mu CC in FV by not nPi
                    //this catches 0Pi as well as anything unusual
                    return kUncatagorisable);
                }
    */


        //------------------------------
        //anti-nu_mu cc
        //------------------------------

        else if (nupdg == -14) {

                if (!inFV /*&& hasLongMuon*/) {
                    return kNuMu_NuMuBarCCincOOFV;
                }

            //anti-nu_mu CC inside FV
            return kNuMuBarCCincFV;


        }

        //------------------------------
        //nu_e CC check
        //------------------------------


        else if (nupdg == 12) {
                return kNuECCinc;
        }


        //------------------------------
        //anti-nu_e CC check
        //------------------------------

        else if(nupdg == -12){
                return kNuEBarCCinc;
        }

        //-----------------------------
        //if we get here, we have a CC interaction that is not nu_mu or nu
        //-----------------------------
        else{
            return kUncatagorisable;
        }

    }

    //Takes a reco intercation, finds its best-matched truth interaction, and returns the interaction type.
    inline double GetTruthInteractionType(const caf::SRInteraction* sr){
        // const caf::SRTrueInteraction* truthInt = GetTruthMatch(sr);

        // return TruthInteractionChecker(truthInt);

    }


}

 // namespace ana::numucc0pi
