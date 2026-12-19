#include "FEFSG.h"

#include <cmath>

double FEFSG::U(double J, double Jstar) const
{
    const double ratio = J / Jstar;
    switch (m_npmodel)
    {
    case 1:
    case 3:
        return 0.25 * m_K * (ratio * ratio - 1.0 - 2.0 * std::log(ratio));
    case 2:
        // The Jstar factor makes dU/dJ agree with the fork's Abaqus pressure.
        return 0.5 * m_K * Jstar * (ratio - 1.0) * (ratio - 1.0);
    default:
        const double logRatio = std::log(ratio);
        return 0.5 * m_K * logRatio * logRatio;
    }
}

double FEFSG::UJ(double J, double Jstar) const
{
    switch (m_npmodel)
    {
    case 1:
    case 3:
        return 0.5 * m_K * (J / (Jstar * Jstar) - 1.0 / J);
    case 2:
        return m_K * (J / Jstar - 1.0);
    default:
        return m_K * std::log(J / Jstar) / J;
    }
}

double FEFSG::UJJ(double J, double Jstar) const
{
    switch (m_npmodel)
    {
    case 1:
    case 3:
        return 0.5 * m_K * (1.0 / (Jstar * Jstar) + 1.0 / (J * J));
    case 2:
        return m_K / Jstar;
    default:
        return m_K * (1.0 - std::log(J / Jstar)) / (J * J);
    }
}

mat3ds FEFSG::Stress(FEMaterialPoint& mp)
{
    auto& elastic = *mp.ExtractData<FEElasticMaterialPoint>();
    const auto& growth = *mp.ExtractData<GRMaterialPoint>();
    elastic.m_p = growth.m_Lk + UJ(elastic.m_J, growth.m_J_star);

    mat3ds devStress;
    tens4ds devTangent;
    DevStressTangent(mp, devStress, devTangent);
    return devStress + mat3dd(elastic.m_p);
}

tens4ds FEFSG::Tangent(FEMaterialPoint& mp)
{
    auto& elastic = *mp.ExtractData<FEElasticMaterialPoint>();
    const auto& growth = *mp.ExtractData<GRMaterialPoint>();
    const double J = elastic.m_J;
    const double Jstar = growth.m_J_star;
    elastic.m_p = growth.m_Lk + UJ(J, Jstar);
    const double dpdJ = UJJ(J, Jstar);

    mat3ds devStress;
    tens4ds devTangent;
    DevStressTangent(mp, devStress, devTangent);

    const mat3dd identity(1.0);
    const tens4ds IxI = dyad1s(identity);
    return devTangent + (IxI - 2.0 * dyad4s(identity)) * elastic.m_p
        + IxI * (J * dpdJ);
}

double FEFSG::StrainEnergyDensity(FEMaterialPoint& mp)
{
    const auto& elastic = *mp.ExtractData<FEElasticMaterialPoint>();
    const auto& growth = *mp.ExtractData<GRMaterialPoint>();
    return U(elastic.m_J, growth.m_J_star);
}
