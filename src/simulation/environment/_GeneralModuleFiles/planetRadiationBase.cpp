/*
 ISC License

 Copyright (c) 2026, PIC4SeR & AVS Lab, Politecnico di Torino & Argotec S.R.L., University of Colorado Boulder

 Permission to use, copy, modify, and/or distribute this software for any
 purpose with or without fee is hereby granted, provided that the above
 copyright notice and this permission notice appear in all copies.

 THE SOFTWARE IS PROVIDED "AS IS" AND THE AUTHOR DISCLAIMS ALL WARRANTIES
 WITH REGARD TO THIS SOFTWARE INCLUDING ALL IMPLIED WARRANTIES OF
 MERCHANTABILITY AND FITNESS. IN NO EVENT SHALL THE AUTHOR BE LIABLE FOR
 ANY SPECIAL, DIRECT, INDIRECT, OR CONSEQUENTIAL DAMAGES OR ANY DAMAGES
 WHATSOEVER RESULTING FROM LOSS OF USE, DATA OR PROFITS, WHETHER IN AN
 ACTION OF CONTRACT, NEGLIGENCE OR OTHER TORTIOUS ACTION, ARISING OUT OF
 OR IN CONNECTION WITH THE USE OR PERFORMANCE OF THIS SOFTWARE.
*/

#include "simulation/environment/_GeneralModuleFiles/planetRadiationBase.h"
#include "architecture/utilities/avsEigenSupport.h"
#include "architecture/utilities/astroConstants.h"
#include "architecture/utilities/linearAlgebra.h"

#include <cmath>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include <filesystem>
namespace fs = std::filesystem;


void PlanetGrid::initialize(BSKLogger bskLogger)
{
    // --- Authalic correction coefficients (standard spheroid-to-sphere area mapping) ---
    this->hasAuthalic = false;
    std::fill(std::begin(this->t_aut), std::end(this->t_aut), 0.0);
    if (this->REQ_m > 0.0 && this->RP_m > 0.0 && this->RP_m != this->REQ_m) {
        const double e  = std::sqrt(1.0 - pow(this->RP_m, 2) / pow(this->REQ_m, 2));
        const double e2 = pow(e, 2), e4 = pow(e2, 2), e6 = e4 * e2;
        this->t_aut[0] = e2 / 3.0 + 31.0 * e4 / 180.0 + 59.0 * e6 / 560.0;
        this->t_aut[1] = 17.0 * e4 / 360.0 + 61.0 * e6 / 1260.0;
        this->t_aut[2] = 383.0 * e6 / 45360.0;
        this->hasAuthalic = true;
    }

    // --- Validate albedo data mode ---
    if (this->useAlbedoData && this->albedoDataPath.empty()) {
        bskLogger.bskLog(BSK_ERROR,
            "PlanetGrid::initialize(): useAlbedoData is true but albedoDataPath is empty. "
            "Provide a valid albedoDataPath and albedoDataFile, or set useAlbedoData to false.");
    }

    // --- Load CSV or fill with constant albedo ---
    std::vector<std::vector<double>> albGrid;
    if (!this->albedoDataPath.empty()) {
        this->useAlbedoData = true;
        albGrid = this->loadAlbedoGridFromCsv(bskLogger);
        if (albGrid.empty()) {
            bskLogger.bskLog(BSK_ERROR, "PlanetGrid::initialize(): failed to load albedo grid.");
        }
        this->nLat = static_cast<int>(albGrid.size());
        this->nLon = static_cast<int>(albGrid[0].size());
    }

    // --- Build lat/lon grid ---
    this->latDiff = (180.0 / this->nLat) * M_PI / 180.0;  // [rad]
    this->lonDiff = (360.0 / this->nLon) * M_PI / 180.0;  // [rad]
    const int halfLat = this->nLat / 2;
    const int halfLon = this->nLon / 2;

    std::vector<double> gdlat(this->nLat), gdlon(this->nLon);
    for (int i = 0; i < this->nLat; ++i) { gdlat[i] = (i - halfLat + 0.5) * this->latDiff; }
    for (int j = 0; j < this->nLon; ++j) { gdlon[j] = (j - halfLon + 0.5) * this->lonDiff; }

    // --- Precompute patch directions (P frame) and normalised areas ---
    const int nPatches = this->nLat * this->nLon;
    this->patchDirs_P.resize(nPatches);
    this->normAreas.resize(nPatches);
    this->patchAlbedo.resize(nPatches);

    for (int ilat = 0; ilat < this->nLat; ++ilat) {
        const double lat  = gdlat[ilat];  // [rad]
        double lat1 = lat + 0.5 * this->latDiff;  // [rad]
        double lat2 = lat - 0.5 * this->latDiff;  // [rad]

        if (this->hasAuthalic) {
            lat1 -= this->t_aut[0]*std::sin(2.0*lat1) - t_aut[1]*std::sin(4.0*lat1)
                  + this->t_aut[2]*std::sin(6.0*lat1);  // [rad]
            lat2 -= this->t_aut[0]*std::sin(2.0*lat2) - t_aut[1]*std::sin(4.0*lat2)
                  + this->t_aut[2]*std::sin(6.0*lat2);  // [rad]
        }
        const double normArea = lonDiff * std::fabs(std::sin(lat1) - std::sin(lat2));  // [sr]
        const double cosLat = std::cos(lat), sinLat = std::sin(lat);  // [-]

        for (int ilon = 0; ilon < this->nLon; ++ilon) {
            const int k = ilat * this->nLon + ilon;
            const double lon = gdlon[ilon];  // [rad]
            this->patchDirs_P[k] = {cosLat*std::cos(lon), cosLat*std::sin(lon), sinLat};  // [-]
            this->normAreas[k]   = normArea;  // [sr]
            this->patchAlbedo[k] = this->useAlbedoData ? albGrid[ilat][ilon] : this->albedoAvg;  // [-]
        }
    }
}

std::vector<std::vector<double>> PlanetGrid::loadAlbedoGridFromCsv(BSKLogger bskLogger) const
{
    std::error_code ec;

    fs::path base = fs::canonical(this->albedoDataPath, ec);
    if (ec) {
        bskLogger.bskLog(BSK_ERROR,
            "PlanetGrid::initialize(): invalid albedoDataPath '%s' (%s)",
            this->albedoDataPath.c_str(), ec.message().c_str());
    }

    ec.clear();
    fs::path filePath = fs::weakly_canonical(base / this->albedoDataFile, ec);
    if (ec) {
        bskLogger.bskLog(BSK_ERROR,
            "PlanetGrid::initialize(): invalid albedo file path '%s' (%s)",
            (base / this->albedoDataFile).string().c_str(), ec.message().c_str());
    }

    auto [baseEnd, _] = std::mismatch(base.begin(), base.end(), filePath.begin());
    if (baseEnd != base.end()) {
        bskLogger.bskLog(BSK_ERROR, "PlanetGrid::initialize(): path not acceptable.");
    }

    std::ifstream input(filePath);
    if (!input) {
        bskLogger.bskLog(BSK_ERROR,
            "PlanetGrid::initialize(): cannot open albedo file: %s", filePath.string().c_str());
    }

    std::vector<std::vector<double>> albGrid;
    std::string line = "", field = "";
    int expectedColumns = -1;
    int lineNumber = 0;

    while (std::getline(input, line)) {
        std::vector<double> row;
        std::stringstream ss(line);

        try {
            while (std::getline(ss, field, ',')) {
                field.erase(0, field.find_first_not_of(" \t\n\r"));
                auto last = field.find_last_not_of(" \t\n\r");

                if (last != std::string::npos) {
                    field.erase(last + 1);
                    if (field.empty()) {
                        bskLogger.bskLog(BSK_ERROR, "PlanetGrid::initialize(): empty field encountered.");
                    }
                } else {
                    bskLogger.bskLog(BSK_ERROR, "PlanetGrid::initialize(): empty field encountered.");
                }

                double val = 0.0;
                std::istringstream iss(field);
                iss.imbue(std::locale::classic());
                if (!(iss >> val)) {
                    bskLogger.bskLog(BSK_ERROR, "PlanetGrid::initialize(): invalid double: %s", field.c_str());
                }

                row.push_back(val);
            }
        } catch (const std::exception& e) {
            bskLogger.bskLog(BSK_ERROR,
                "PlanetGrid::initialize(): invalid data format in file %s at line %d - %s",
                filePath.string().c_str(), lineNumber, e.what());
        }

        if (!row.empty()) {
            if (expectedColumns == -1) {
                expectedColumns = static_cast<int>(row.size());
            } else if (static_cast<int>(row.size()) != expectedColumns) {
                bskLogger.bskLog(BSK_ERROR,
                    "PlanetGrid::initialize(): inconsistent number of columns in file %s",
                    filePath.string().c_str());
            }
            albGrid.push_back(row);
        }
        ++lineNumber;
    }

    if (albGrid.empty() || albGrid[0].empty()) {
        bskLogger.bskLog(BSK_ERROR,
            "PlanetGrid::initialize(): empty albedo file: %s", filePath.string().c_str());
    }

    return albGrid;
}

std::vector<PatchResult> PlanetGrid::computePatches(
    const double r_sat_N[3],
    const double r_sun_N[3],
    const double r_planet_N[3],
    double       J20002Pfix[3][3],
    double       R_planet,
    const double S_sun) const
{
    // P->N rotation: Eigen column-major of row-major array = J20002Pfix^T
    const Eigen::Matrix3d dcm_NP = cArray2EigenMatrixXd(*J20002Pfix, 3, 3);  // [-]

    const Eigen::Vector3d rs(r_sat_N[0]-r_planet_N[0], r_sat_N[1]-r_planet_N[1], r_sat_N[2]-r_planet_N[2]);  // [m]
    const Eigen::Vector3d rS(r_sun_N[0]-r_planet_N[0], r_sun_N[1]-r_planet_N[1], r_sun_N[2]-r_planet_N[2]);  // [m]

    const double R2 = pow(R_planet, 2);  // [m^2]

    std::vector<PatchResult> results;
    results.reserve(static_cast<size_t>(this->nLat * this->nLon) / 2);

    for (int k = 0; k < this->nLat * this->nLon; ++k) {
        const Eigen::Vector3d dir_P(this->patchDirs_P[k][0], this->patchDirs_P[k][1], this->patchDirs_P[k][2]);  // [-]
        const Eigen::Vector3d r_dAP_N = R_planet * (dcm_NP * dir_P);  // [m]
        const Eigen::Vector3d rHat_dAP_N = r_dAP_N / r_dAP_N.norm();  // [-]

        const Eigen::Vector3d r_IdA_N = rs - r_dAP_N;  // [m]
        const double d = r_IdA_N.norm();  // [m]
        const Eigen::Vector3d rHat_IdA_N = r_IdA_N / d;  // [-]

        const double f2 = rHat_dAP_N.dot(rHat_IdA_N);  // [-]
        if (f2 <= 0.0) { continue; }

        const double dArea    = this->normAreas[k] * R2;  // [m^2]
        const double dF_ir = this->irFluxMean * M_1_PI * f2 * dArea / pow(d, 2);  // [W/m^2]

        double dF_alb = 0.0;
        const Eigen::Vector3d r_SdA_N = rS - r_dAP_N;  // [m]
        const double r_SdA_norm = r_SdA_N.norm();  // [m]
        const double f1 = rHat_dAP_N.dot(r_SdA_N / r_SdA_norm);  // [-]
        if (f1 > 0.0) {
            dF_alb = (S_sun * M_1_PI) * this->patchAlbedo[k] * f1 * f2 * dArea / pow(d, 2);  // [W/m^2]
        }

        PatchResult pr;
        pr.albedoFlux    = dF_alb;
        pr.irFlux        = dF_ir;
        pr.rHat_IdA_N[0] = rHat_IdA_N[0]; pr.rHat_IdA_N[1] = rHat_IdA_N[1]; pr.rHat_IdA_N[2] = rHat_IdA_N[2];
        pr.solidAngle    = f2 * dArea / pow(d, 2);
        pr.r_dAP_N[0]    = r_dAP_N[0]; pr.r_dAP_N[1] = r_dAP_N[1]; pr.r_dAP_N[2] = r_dAP_N[2];
        results.push_back(pr);
    }
    return results;
}

void PlanetRadiationBase::addPlanetEntry(ReadFunctor<SpicePlanetStateMsgPayload> msg,
                                          const PlanetGrid& gridConfig)
{
    PlanetEntry e;
    e.planetMsg = msg;
    e.grid      = gridConfig;
    this->planets.push_back(e);
}

void PlanetRadiationBase::Reset(uint64_t CurrentSimNanos)
{
    if (!this->spacecraftStateInMsg.isLinked()) {
        this->bskLogger.bskLog(BSK_ERROR,
            "PlanetRadiationBase (Reset): spacecraftStateInMsg is not linked.");
    }
    if (!this->sunPositionInMsg.isLinked()) {
        this->bskLogger.bskLog(BSK_ERROR,
            "PlanetRadiationBase (Reset): sunPositionInMsg is not linked.");
    }

    // Single-planet backward-compat: build entry from scalar config when none registered.
    // Only enabled for derived classes that opt in (e.g. EarthRadiationModel).
    if (this->planets.empty() && this->allowSinglePlanetFallback()) {
        if (!this->planetInMsg.isLinked()) {
            this->bskLogger.bskLog(BSK_ERROR,
                "PlanetRadiationBase (Reset): planetInMsg is not linked and no planets "
                "were registered via addPlanetEntry().");
        }
        PlanetGrid cfg;
        cfg.nLat          = this->defaultNumLat;
        cfg.nLon          = this->defaultNumLon;
        cfg.irFluxMean    = this->irFluxMean;
        cfg.albedoAvg     = this->albedoAvg;
        cfg.useAlbedoData = this->useAlbedoData;
        cfg.albedoDataPath= this->albedoDataPath;
        cfg.albedoDataFile= this->albedoDataFile;
        cfg.REQ_m         = (this->REQ_m > 0.0) ? this->REQ_m : REQ_EARTH * 1000.0;  // [m]
        cfg.RP_m          = (this->RP_m  > 0.0) ? this->RP_m  : RP_EARTH  * 1000.0;  // [m]
        addPlanetEntry(this->planetInMsg, cfg);
    }

    for (int i = 0; i < static_cast<int>(this->planets.size()); ++i) {
        PlanetEntry& e = this->planets[i];

        SpicePlanetStateMsgPayload pm = e.planetMsg();

        // Hook: Albedo overrides to look up REQ_m, RP_m, albedoAvg from planet name
        this->resolvePlanetEntry(pm, e.grid, i);

        // Authalic planet radius
        const double REQ = e.grid.REQ_m;
        const double RP  = e.grid.RP_m;
        if (RP > 0.0 && RP != REQ) {
            const double ec = std::sqrt(1.0 - pow(RP, 2) / pow(REQ, 2));
            e.R_planet = std::sqrt(pow(REQ, 2) * 0.5
                                   * (1.0 + (1.0 - pow(ec, 2)) / (2.0 * ec)
                                            * std::log((1.0 + ec) / (1.0 - ec))));
        } else {
            e.R_planet = REQ;  // spherical body: authalic radius == equatorial radius
        }

        try {
            e.grid.initialize(this->bskLogger);
        } catch (const std::exception& ex) {
            this->bskLogger.bskLog(BSK_ERROR,
                "PlanetRadiationBase (Reset): grid.initialize(this->bskLogger) failed for planet %d: %s",
                i, ex.what());
        }
    }

    customReset(CurrentSimNanos);
}

void PlanetRadiationBase::UpdateState(uint64_t CurrentSimNanos)
{
    SCStatesMsgPayload         scMsg  = this->spacecraftStateInMsg();
    SpicePlanetStateMsgPayload sunMsg = this->sunPositionInMsg();

    this->onUpdateBegin(scMsg, sunMsg, CurrentSimNanos);

    for (PlanetEntry& e : this->planets) {
        SpicePlanetStateMsgPayload planetMsg = e.planetMsg();
        if (m33Determinant(planetMsg.J20002Pfix) == 0.0) {
            m33SetIdentity(planetMsg.J20002Pfix);
        }

        const double r_SE[3] = {
            sunMsg.PositionVector[0] - planetMsg.PositionVector[0],
            sunMsg.PositionVector[1] - planetMsg.PositionVector[1],
            sunMsg.PositionVector[2] - planetMsg.PositionVector[2]
        };  // [m]
        const double r_SE_norm = std::hypot(r_SE[0], r_SE[1], r_SE[2]);  // [m]
        if (r_SE_norm <= 0) {
            this->bskLogger.bskLog(BSK_ERROR,
                "Distance Sun - planet (%s) <= 0 m.", planetMsg.PlanetName);
            }
        const double S_sun = SOLAR_IRRADIANCE_AU * pow(AU2M, 2) / pow(r_SE_norm, 2);  // [W/m^2]

        // Set eclipse state used by isPatchEclipsed() inside evaluatePlanet()
        this->currentR_SP_N       = Eigen::Vector3d(r_SE[0], r_SE[1], r_SE[2]);  // [m]
        this->currentPlanetRadius = e.R_planet;  // [m]

        this->evaluatePlanet(scMsg, sunMsg, planetMsg, e, S_sun, CurrentSimNanos);
    }

    this->onUpdateEnd(CurrentSimNanos);
}

double PlanetRadiationBase::computeIlluminationAtdA(double          Rplanet,  // [m]
                                                    Eigen::Vector3d r_dAP_N,  // [m]
                                                    Eigen::Vector3d r_SP_N)   // [m]
{
    using std::asin; using std::acos; using std::sqrt; using std::fabs;

    auto safeAsin = [](double x) { return asin(std::max(-1.0, std::min(1.0, x))); };  // [rad]
    auto safeAcos = [](double x) { return acos(std::max(-1.0, std::min(1.0, x))); };  // [rad]

    const double REQ_SUN_M = REQ_SUN * 1000.0;  // [m]

    const Eigen::Vector3d r_SdA_N = r_SP_N - r_dAP_N;  // [m]
    const double s   = r_dAP_N.norm();  // [m]
    const double f_1 = safeAsin((REQ_SUN_M + Rplanet) / r_SP_N.norm());  // [rad]
    const double f_2 = safeAsin((REQ_SUN_M - Rplanet) / r_SP_N.norm());  // [rad]
    const double s_0 = (-r_dAP_N.dot(r_SP_N)) / r_SP_N.norm();  // [m]
    const double c_1 = s_0 + Rplanet / sin(f_1);  // [m]
    const double c_2 = s_0 - Rplanet / sin(f_2);  // [m]
    const double l   = sqrt(std::max(0.0, pow(s, 2) - pow(s_0, 2)));  // [m]
    const double l_1 = c_1 * tan(f_1);  // [m]
    const double l_2 = c_2 * tan(f_2);  // [m]

    const double a = safeAsin(REQ_SUN_M / r_SdA_N.norm());  // [rad]
    const double b = safeAsin(Rplanet   / r_dAP_N.norm());  // [rad]
    const double c = safeAcos((-r_dAP_N.dot(r_SdA_N)) / (r_dAP_N.norm() * r_SdA_N.norm()));  // [rad]

    double illuminationFactor = 1.0;  // [-]
    if (fabs(l) < fabs(l_2) || fabs(l) < fabs(l_1)) {
        if (c < b - a) {
            illuminationFactor = 0.0;  // [-]
        } else if (c < a - b) {
            const double areaSun  = M_PI * pow(a, 2);  // [sr]
            const double areaBody = M_PI * pow(b, 2);  // [sr]
            illuminationFactor = 1.0 - (areaSun - areaBody) / areaSun;  // [-]
        } else if (c < a + b) {
            const double x    = (pow(c, 2) + pow(a, 2) - pow(b, 2)) / (2.0 * c);  // [rad]
            const double y    = sqrt(std::max(0.0, pow(a, 2) - pow(x, 2)));  // [rad]
            const double area = pow(a, 2) * safeAcos(x / a) + pow(b, 2) * safeAcos((c - x) / b) - c * y;  // [sr]
            illuminationFactor = 1.0 - area / (M_PI * pow(a, 2));  // [-]
        }
    }
    return std::max(0.0, std::min(1.0, illuminationFactor));
}

bool PlanetRadiationBase::isPatchEclipsed(const PatchResult&                patch,
                                          const SCStatesMsgPayload&         /*scMsg*/,
                                          const SpicePlanetStateMsgPayload& /*sunMsg*/)
{
    if (!this->getEclipseCase()) { return false; }
    return this->computeIlluminationAtdA(this->currentPlanetRadius,
                              Eigen::Vector3d(patch.r_dAP_N[0],
                                             patch.r_dAP_N[1],
                                             patch.r_dAP_N[2]),
                              this->currentR_SP_N) < 0.001;
}

const bool PlanetRadiationBase::getEclipseCase() {
    static bool warned = false;
    if (this->m_eclipseCase != this->eclipseCase) {
        if (!warned) {
            this->bskLogger.bskLog(BSK_WARNING,
                "The flag eclipseCase will become a protected member after May 1st 2027. "
                "Use setEclipseCase()/getEclipseCase() instead.");
            warned = true;
            }
        this->m_eclipseCase = this->eclipseCase;
    }
    return this->m_eclipseCase;
}

void PlanetRadiationBase::setEclipseCase(bool value) {
    static bool warned = false;
    if (!warned) {
        this->bskLogger.bskLog(BSK_WARNING,
            "The flag eclipseCase will become a protected member after May 1st 2027. "
            "Use setEclipseCase()/getEclipseCase() instead.");
        warned = true;
    }
    this->eclipseCase = value;
    this->m_eclipseCase = value;
}
