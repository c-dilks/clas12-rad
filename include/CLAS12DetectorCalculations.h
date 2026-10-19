/**
 * @file CLAS12DetectorCalculations.h
 * @brief Declarative, lazy timing and vertex calculations for CLAS12 reactions.
 * @details Evaluates particle vertex times directly from (pmag, e) using
 *          beta = p / E without square roots or mass dependencies. Math kernels
 *          are optimized for lock-free, branchless SIMD execution.
 */

#pragma once

#include "CommonDefines.h"
#include "Constants.h"
#include "ConfigReaction.h"
#include <ROOT/RVec.hxx>
#include <string>
#include <cmath>
#include <stdexcept>

namespace rad {
namespace clas12 {

    /**
     * @brief Methodology used to evaluate the event start time.
     */
    enum class StartTimeOption {
        EventBank,       ///< REC::Event.startTime (Event Builder default)
        FTB,             ///< REC::Event.FTBStartTime (Forward Tracking Based)
        ParticleRF,      ///< Reference particle vertex time locked to accelerator RF
        ParticleVt,      ///< Direct REC::Particle.vt of reference particle
        ParticleVtFTB,   ///< Direct RECFT::Particle.vt of reference particle
        HighMomentumRF   ///< Highest momentum candidate locked to accelerator RF
    };

    class CLAS12DetectorCalculations;

    namespace util {
        /**
         * @brief Evaluates the fastest candidate per combination and returns RF-corrected start times.
         * @param vtimes Candidate vertex time arrays per particle.
         * @param pmags Candidate momentum magnitude arrays per particle.
         * @param rf Accelerator RF time array.
         * @param targetZ Target z offset in cm.
         * @param rfBucketLength RF bucket duration in ns.
         * @param rfLargeInteger Multiplier for phase modulo arithmetic.
         * @return Array of start times calculated from the highest momentum candidate.
         */
        RVecResultType CalculateFastestRF(
            const ROOT::RVec<RVecResultType>& vtimes,
            const ROOT::RVec<RVecResultType>& pmags,
            const RVecResultType& rf,
            ResultType_t targetZ,
            ResultType_t rfBucketLength,
            int rfLargeInteger);
    } // namespace util

    /**
     * @class CLAS12DetectorCalculations
     * @brief Synthesizes particle vertex time, event start time, and delta time lazily.
     */
    class CLAS12DetectorCalculations {
    public:
        /**
         * @brief Default constructor initializing standard CLAS12 timing constants.
         */
        CLAS12DetectorCalculations();

        /**
         * @brief Default virtual destructor[cite: 6].
         */
        virtual ~CLAS12DetectorCalculations() = default;

        // --- Configuration Mutators ---

        /**
         * @brief Sets the event start time calculation strategy.
         * @param option Desired method from StartTimeOption enum.
         */
        void SetStartTimeOption(StartTimeOption option);

        /**
         * @brief Sets the reference candidate name (e.g. "scat_ele") for RF start time.
         * @param particleName Registered candidate name.
         */
        void SetReferenceParticle(const std::string& particleName);

        /**
         * @brief Sets the target Z-position offset in cm.
         * @param targetZ Target center z-coordinate along the beam axis.
         */
        void SetTargetZ(ResultType_t targetZ);

        /**
         * @brief Sets the accelerator RF bucket period in ns.
         * @param rfBucketLength RF bunch periodicity (default: 2.004 ns).
         */
        void SetRfBucketLength(ResultType_t rfBucketLength);

        // --- Configuration Accessors ---

        /**
         * @brief Gets current event start time calculation strategy.
         * @return Currently active StartTimeOption.
         */
        StartTimeOption GetStartTimeOption() const;

        /**
         * @brief Gets the reference candidate particle name.
         * @return Name of the reference particle.
         */
        const std::string& GetReferenceParticle() const;

        /**
         * @brief Gets the target Z-position offset in cm.
         * @return Center Z-position in cm.
         */
        ResultType_t GetTargetZ() const;

        /**
         * @brief Gets the accelerator RF bucket length in ns.
         * @return Periodicity in ns.
         */
        ResultType_t GetRfBucketLength() const;

        // --- Column Definition API ---

        /**
         * @brief Defines the event start time column lazily in the RDataFrame graph.
         * @param rxn The ConfigReaction instance managing the RDataFrame graph.
         * @param type The stream prefix (Default: "rec_").
         * @return Column name of the defined start time.
         */
        std::string DefineStartTime(ConfigReaction& rxn, const std::string& type = consts::data_type::Rec());

        /**
         * @brief Defines the particle vertex time (tv = t - path * E / (p * c)) lazily.
         * @param rxn The ConfigReaction instance.
         * @param particleName The physics candidate name.
         * @param type The stream prefix (Default: "rec_").
         * @return Column name of the defined vertex time.
         */
        std::string DefineVertexTime(ConfigReaction& rxn, const std::string& particleName, const std::string& type = consts::data_type::Rec());

        /**
         * @brief Defines DeltaTime (DeltaTime = tv - startTime) lazily for a single particle.
         * @param rxn The ConfigReaction instance.
         * @param particleName The physics candidate name.
         * @param startTimeCol Explicit start time column name (optional; if empty uses default).
         * @param type The stream prefix (Default: "rec_").
         * @return Column name of the defined delta time.
         */
        std::string DefineDeltaTime(ConfigReaction& rxn, const std::string& particleName, 
                                    const std::string& startTimeCol = "", const std::string& type = consts::data_type::Rec());

        /**
         * @brief Defines DeltaTime and VertexTime for a list of particles (or all reaction particles).
         * @param rxn The ConfigReaction instance.
         * @param particleNames Vector of candidate names. If empty, uses rxn.ParticleNames().
         * @param type The stream prefix (Default: "rec_").
         */
        void DefineDeltaTimes(ConfigReaction& rxn, const ParticleNames_t& particleNames = {}, const std::string& type = consts::data_type::Rec());

        /**
         * @brief Master Builder: Defines event start time and delta times for all candidates.
         * @param rxn The ConfigReaction instance.
         * @param type The stream prefix (Default: "rec_").
         */
        void BuildAll(ConfigReaction& rxn, const std::string& type = consts::data_type::Rec());

        // --- Vectorized Math Kernels ---

        /**
         * @brief Evaluates vertex time using (time, path, pmag, energy) with branchless SIMD arithmetic.
         * @param time Hit time array in ns.
         * @param path Track path length array in cm.
         * @param pmag Momentum magnitude array in GeV/c.
         * @param energy Total energy array in GeV.
         * @return Array of calculated vertex times in ns.
         */
        static RVecResultType CalculateVertexTime(const RVecResultType& time, const RVecResultType& path,
                                                  const RVecResultType& pmag, const RVecResultType& energy);

        /**
         * @brief Locks a reference vertex time to the accelerator RF bucket.
         * @param refVTime Reference candidate vertex time array in ns.
         * @param rfTime Accelerator RF time array in ns.
         * @param targetZ Target z offset in cm.
         * @param rfBucketLength Period of RF bucket in ns.
         * @param rfLargeInt Multiplier for phase modulo arithmetic.
         * @return Array of RF-corrected start times in ns.
         */
        static RVecResultType CalculateRFStartTime(const RVecResultType& refVTime, const RVecResultType& rfTime,
                                                   ResultType_t targetZ, ResultType_t rfBucketLength, int rfLargeInt);

        /**
         * @brief Calculates DeltaTime (tv - startTime) accommodating scalar-broadcast start times.
         * @param vTime Particle vertex time array in ns.
         * @param startTime Start time array in ns.
         * @return Array of DeltaTime residuals in ns.
         */
        static RVecResultType CalculateDeltaTime(const RVecResultType& vTime, const RVecResultType& startTime);

    private:
        /**
         * @brief Resolves the RF time column name present in the reaction frame.
         * @param rxn The ConfigReaction instance.
         * @param type The stream prefix.
         * @return The verified column name.
         * @throw std::runtime_error If no valid RF time column is found.
         */
        std::string ResolveRFTimeColumn(ConfigReaction& rxn, const std::string& type) const;

        StartTimeOption _startTimeOption;
        std::string _refParticle;
        ResultType_t _targetZ;
        ResultType_t _rfBucketLength;
        int _rfLargeInteger;

        static constexpr ResultType_t kSpeedOfLight = 29.9792458; // cm / ns
    };

    // ========================================================================
    // Inline Implementations
    // ========================================================================

    inline CLAS12DetectorCalculations::CLAS12DetectorCalculations()
        : _startTimeOption(StartTimeOption::EventBank),
          _refParticle(consts::ScatEle()),
          _targetZ(0.0),
          _rfBucketLength(2.004),
          _rfLargeInteger(800) {}

    inline void CLAS12DetectorCalculations::SetStartTimeOption(StartTimeOption option) { 
        _startTimeOption = option; 
    }

    inline void CLAS12DetectorCalculations::SetReferenceParticle(const std::string& particleName) { 
        _refParticle = particleName; 
    }

    inline void CLAS12DetectorCalculations::SetTargetZ(ResultType_t targetZ) { 
        _targetZ = targetZ; 
    }

    inline void CLAS12DetectorCalculations::SetRfBucketLength(ResultType_t rfBucketLength) { 
        _rfBucketLength = rfBucketLength; 
    }

    inline StartTimeOption CLAS12DetectorCalculations::GetStartTimeOption() const { 
        return _startTimeOption; 
    }

    inline const std::string& CLAS12DetectorCalculations::GetReferenceParticle() const { 
        return _refParticle; 
    }

    inline ResultType_t CLAS12DetectorCalculations::GetTargetZ() const { 
        return _targetZ; 
    }

    inline ResultType_t CLAS12DetectorCalculations::GetRfBucketLength() const { 
        return _rfBucketLength; 
    }

    inline std::string CLAS12DetectorCalculations::ResolveRFTimeColumn(ConfigReaction& rxn, const std::string& type) const {
        if (rxn.ColumnExists(type + "event_RFTime")) return type + "event_RFTime";
        if (rxn.ColumnExists(type + "RF_time"))      return type + "RF_time";
        if (rxn.ColumnExists("rec_event_RFTime"))    return "rec_event_RFTime";
        if (rxn.ColumnExists("rec_RF_time"))         return "rec_RF_time";
        throw std::runtime_error("[CLAS12DetectorCalculations] Could not find valid RF time column for stream: " + type);
    }

    inline RVecResultType CLAS12DetectorCalculations::CalculateVertexTime(
        const RVecResultType& time, const RVecResultType& path,
        const RVecResultType& pmag, const RVecResultType& energy) 
    {
        const size_t nEntries = time.size();
        RVecResultType vtime(nEntries);
        const ResultType_t invalid = consts::InvalidEntry<ResultType_t>();

        #pragma omp simd
        for (size_t i = 0; i < nEntries; ++i) {
            bool valid = !(consts::IsInvalidEntry(time[i]) || std::isnan(time[i]) ||
                           consts::IsInvalidEntry(path[i]) || std::isnan(path[i]) || path[i] <= 0.0 ||
                           consts::IsInvalidEntry(energy[i]) || std::isnan(energy[i]) || energy[i] <= 0.0 ||
                           consts::IsInvalidEntry(pmag[i]) || std::isnan(pmag[i]) || pmag[i] <= 0.0);

            ResultType_t safe_p = valid ? pmag[i] : 1.0;
            ResultType_t safe_denom = safe_p * kSpeedOfLight;

            // beta = p / E  =>  dt = path / (beta * c) = (path * E) / (p * c)
            vtime[i] = valid ? (time[i] - (path[i] * energy[i]) / safe_denom) : invalid;
        }
        return vtime;
    }

    inline RVecResultType CLAS12DetectorCalculations::CalculateRFStartTime(
        const RVecResultType& refVTime, const RVecResultType& rfTime, 
        ResultType_t targetZ, ResultType_t rfBucketLength, int rfLargeInt)
    {
        const size_t nEntries = refVTime.size();
        RVecResultType startTime(nEntries);
        const ResultType_t invalid = consts::InvalidEntry<ResultType_t>();

        if (rfTime.empty() || consts::IsInvalidEntry(rfTime[0]) || std::isnan(rfTime[0])) {
            std::fill(startTime.begin(), startTime.end(), invalid);
            return startTime;
        }

        const ResultType_t rft = rfTime[0];
        const ResultType_t targetCorr = targetZ / kSpeedOfLight;

        #pragma omp simd
        for (size_t i = 0; i < nEntries; ++i) {
            bool valid = !(consts::IsInvalidEntry(refVTime[i]) || std::isnan(refVTime[i]));
            ResultType_t safe_ref = valid ? refVTime[i] : 0.0;
            ResultType_t deltatr = -safe_ref + rft + (rfLargeInt + 0.5) * rfBucketLength;
            ResultType_t rfCorr = std::fmod(deltatr, rfBucketLength) - (rfBucketLength / 2.0);
            
            startTime[i] = valid ? (safe_ref + rfCorr - targetCorr) : invalid;
        }
        return startTime;
    }

    inline RVecResultType CLAS12DetectorCalculations::CalculateDeltaTime(
        const RVecResultType& vTime, const RVecResultType& startTime)
    {
        const size_t nEntries = vTime.size();
        RVecResultType delta(nEntries);
        const ResultType_t invalid = consts::InvalidEntry<ResultType_t>();

        if (vTime.empty()) return delta;
        if (startTime.empty()) {
            std::fill(delta.begin(), delta.end(), invalid);
            return delta;
        }

        if (startTime.size() == 1) {
            ResultType_t st = startTime[0];
            #pragma omp simd
            for (size_t i = 0; i < nEntries; ++i) {
                bool valid = !(consts::IsInvalidEntry(vTime[i]) || consts::IsInvalidEntry(st) || std::isnan(vTime[i]) || std::isnan(st));
                delta[i] = valid ? (vTime[i] - st) : invalid;
            }
        } else {
            #pragma omp simd
            for (size_t i = 0; i < nEntries; ++i) {
                ResultType_t st = (i < startTime.size()) ? startTime[i] : invalid;
                bool valid = !(consts::IsInvalidEntry(vTime[i]) || consts::IsInvalidEntry(st) || std::isnan(vTime[i]) || std::isnan(st));
                delta[i] = valid ? (vTime[i] - st) : invalid;
            }
        }
        return delta;
    }

    inline RVecResultType util::CalculateFastestRF(
        const ROOT::RVec<RVecResultType>& vtimes,
        const ROOT::RVec<RVecResultType>& pmags,
        const RVecResultType& rf,
        ResultType_t targetZ,
        ResultType_t rfBucketLength,
        int rfLargeInteger)
    {
        if (vtimes.empty() || vtimes[0].empty()) return RVecResultType{};

        const size_t nCombos = vtimes[0].size();
        const size_t nParts = vtimes.size();
        RVecResultType fastestVt(nCombos);
        const ResultType_t invalid = consts::InvalidEntry<ResultType_t>();

        for (size_t ic = 0; ic < nCombos; ++ic) {
            ResultType_t maxP = -1.0;
            ResultType_t bestVt = invalid;
            for (size_t ip = 0; ip < nParts; ++ip) {
                bool valid = !(consts::IsInvalidEntry(vtimes[ip][ic]) || std::isnan(vtimes[ip][ic]) ||
                               consts::IsInvalidEntry(pmags[ip][ic])  || std::isnan(pmags[ip][ic]));
                ResultType_t p = pmags[ip][ic];
                
                if (valid && p > maxP) {
                    maxP = p;
                    bestVt = vtimes[ip][ic];
                }
            }
            fastestVt[ic] = bestVt;
        }
        return CLAS12DetectorCalculations::CalculateRFStartTime(fastestVt, rf, targetZ, rfBucketLength, rfLargeInteger);
    }

    inline std::string CLAS12DetectorCalculations::DefineVertexTime(
        ConfigReaction& rxn, const std::string& particleName, const std::string& type) 
    {
        std::string outCol = type + particleName + "_VertexTime";
        if (rxn.ColumnExists(outCol)) return outCol;

        std::string tCol    = type + particleName + "_Time";
        std::string pCol    = type + particleName + "_Path";
        std::string pmagCol = type + particleName + "_pmag";
        std::string eCol    = type + particleName + "_e";

        if (!rxn.ColumnExists(tCol)) {
            throw std::runtime_error("[CLAS12DetectorCalculations] Missing time column '" + tCol + 
                                     "'. Ensure det_builder.BuildAll() was called before timing configuration.");
        }
        if (!rxn.ColumnExists(pCol)) {
            throw std::runtime_error("[CLAS12DetectorCalculations] Missing path column '" + pCol + 
                                     "'. Ensure det_builder.BuildAll() was called before timing configuration.");
        }
        if (!rxn.ColumnExists(pmagCol)) {
            throw std::runtime_error("[CLAS12DetectorCalculations] Missing momentum magnitude column '" + pmagCol + 
                                     "' for particle: " + particleName);
        }
        if (!rxn.ColumnExists(eCol)) {
            throw std::runtime_error("[CLAS12DetectorCalculations] Missing energy column '" + eCol + 
                                     "' for particle: " + particleName);
        }

        rxn.Define(outCol, [](const RVecResultType& t, const RVecResultType& l,
                              const RVecResultType& p, const RVecResultType& e) {
            return CalculateVertexTime(t, l, p, e);
        }, {tCol, pCol, pmagCol, eCol});

        return outCol;
    }

   inline std::string CLAS12DetectorCalculations::DefineStartTime(ConfigReaction& rxn, const std::string& type) {
    std::string outCol = type + "startTime";
    if (rxn.ColumnExists(outCol)) return outCol;

    switch (_startTimeOption) {
        case StartTimeOption::EventBank: {
            std::string inCol = type + "event_startTime";
            if (!rxn.ColumnExists(inCol)) inCol = "rec_event_startTime";
            if (!rxn.ColumnExists(inCol)) {
                throw std::runtime_error("[CLAS12DetectorCalculations] Start time column not found ('" + 
                                         type + "event_startTime' or 'rec_event_startTime').");
            }
            // Explicitly typed float parameter allows CallableTraits to deduce types
            rxn.Define(outCol, [](float st) { return RVecResultType{static_cast<ResultType_t>(st)}; }, {inCol});
            break;
        }
        case StartTimeOption::FTB: {
            std::string inCol = type + "event_FTBStartTime";
            if (!rxn.ColumnExists(inCol)) inCol = "rec_event_FTBStartTime";
            if (!rxn.ColumnExists(inCol)) {
                throw std::runtime_error("[CLAS12DetectorCalculations] FTB start time column not found ('" + 
                                         type + "event_FTBStartTime' or 'rec_event_FTBStartTime').");
            }
            // Explicitly typed float parameter allows CallableTraits to deduce types
            rxn.Define(outCol, [](float st) { return RVecResultType{static_cast<ResultType_t>(st)}; }, {inCol});
            break;
        }
        case StartTimeOption::ParticleRF: {
            std::string vtCol = DefineVertexTime(rxn, _refParticle, type);
            std::string rfCol = ResolveRFTimeColumn(rxn, type);
            ResultType_t tz = _targetZ;
            ResultType_t rfb = _rfBucketLength;
            int rfi = _rfLargeInteger;

            rxn.Define(outCol, [tz, rfb, rfi](const RVecResultType& vt, const RVecResultType& rf) {
                return CalculateRFStartTime(vt, rf, tz, rfb, rfi);
            }, {vtCol, rfCol});
            break;
        }
        case StartTimeOption::ParticleVt: {
            std::string inCol = type + _refParticle + "_vt";
            if (!rxn.ColumnExists(inCol)) {
                throw std::runtime_error("[CLAS12DetectorCalculations] Particle Vt column '" + inCol + "' does not exist.");
            }
            rxn.Define(outCol, inCol);
            break;
        }
        case StartTimeOption::ParticleVtFTB: {
            std::string inCol = type + _refParticle + "_vt_FTB";
            if (!rxn.ColumnExists(inCol)) {
                throw std::runtime_error("[CLAS12DetectorCalculations] Particle FTB Vt column '" + inCol + "' does not exist.");
            }
            rxn.Define(outCol, inCol);
            break;
        }
        case StartTimeOption::HighMomentumRF: {
            const auto& pNames = rxn.ParticleNames();
            if (pNames.empty()) {
                throw std::runtime_error("[CLAS12DetectorCalculations] HighMomentumRF requires at least one registered particle.");
            }

            std::string vtList, pmagList;
            for (size_t i = 0; i < pNames.size(); ++i) {
                std::string vt = DefineVertexTime(rxn, pNames[i], type);
                vtList   += (i == 0 ? "" : ", ") + vt;
                pmagList += (i == 0 ? "" : ", ") + type + pNames[i] + "_pmag";
            }

            std::string rfCol = ResolveRFTimeColumn(rxn, type);

            std::string expr = "rad::clas12::util::CalculateFastestRF({" + vtList + "}, {" + 
                               pmagList + "}, " + rfCol + ", " + 
                               std::to_string(_targetZ) + ", " + 
                               std::to_string(_rfBucketLength) + ", " + 
                               std::to_string(_rfLargeInteger) + ")";

            rxn.Define(outCol, expr);
            break;
        }
    }
    return outCol;
}

    inline std::string CLAS12DetectorCalculations::DefineDeltaTime(
        ConfigReaction& rxn, const std::string& particleName, 
        const std::string& startTimeCol, const std::string& type) 
    {
        std::string outCol = type + particleName + "_DeltaTime";
        if (rxn.ColumnExists(outCol)) return outCol;

        std::string vtCol = DefineVertexTime(rxn, particleName, type);
        std::string stCol = startTimeCol.empty() ? DefineStartTime(rxn, type) : startTimeCol;

        rxn.Define(outCol, [](const RVecResultType& vt, const RVecResultType& st) {
            return CalculateDeltaTime(vt, st);
        }, {vtCol, stCol});

        return outCol;
    }

    inline void CLAS12DetectorCalculations::DefineDeltaTimes(
        ConfigReaction& rxn, const ParticleNames_t& particleNames, const std::string& type) 
    {
        const auto& targetParticles = particleNames.empty() ? rxn.FinalParticleNames() : particleNames;
        std::string stCol = DefineStartTime(rxn, type);

        for (const auto& pName : targetParticles) {
            DefineDeltaTime(rxn, pName, stCol, type);
        }
    }

    inline void CLAS12DetectorCalculations::BuildAll(ConfigReaction& rxn, const std::string& type) {
        DefineDeltaTimes(rxn, rxn.FinalParticleNames(), type);
    }

} // namespace clas12
} // namespace rad
