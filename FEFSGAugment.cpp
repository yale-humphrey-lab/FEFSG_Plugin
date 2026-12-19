#include "FEFSG.h"

#include <FECore/FEAnalysis.h>
#include <FECore/FEModel.h>
#include <FECore/FESolver.h>
#include <FECore/FESolidDomain.h>
#include <FECore/log.h>

#include <algorithm>
#include <cmath>

BEGIN_FECORE_CLASS(FEFSGAugment, FENLConstraint)
    ADD_PARAMETER(m_domain, "domain");
    ADD_PARAMETER(m_augtol, FE_RANGE_GREATER(0.0), "atol");
    ADD_PARAMETER(m_minaug, FE_RANGE_GREATER_OR_EQUAL(0), "minaug");
    ADD_PARAMETER(m_maxaug, FE_RANGE_GREATER_OR_EQUAL(0), "maxaug");
    ADD_PARAMETER(m_growthRelaxation, FE_RANGE_LEFT_OPEN(0.0, 1.0), "growth_relaxation");
END_FECORE_CLASS();

FEFSGAugment::FEFSGAugment(FEModel* fem) : FENLConstraint(fem)
{
}

bool FEFSGAugment::Init()
{
    if (!FENLConstraint::Init()) return false;

    auto* domain = dynamic_cast<FESolidDomain*>(GetFEModel()->GetMesh().FindDomain(m_domain));
    if (!domain || !dynamic_cast<FEFSG*>(domain->GetMaterial()))
    {
        feLogError("FSG augmentation requires an FSG solid domain. Check domain '%s'.", m_domain.c_str());
        return false;
    }
    if (m_maxaug > 0 && m_maxaug < m_minaug)
    {
        feLogError("FSG augmentation requires maxaug >= minaug or maxaug = 0.");
        return false;
    }
    return true;
}

bool FEFSGAugment::Augment(int naug, const FETimeInfo&)
{
    auto& model = *GetFEModel();
    auto& domain = static_cast<FESolidDomain&>(*model.GetMesh().FindDomain(m_domain));
    if (naug == 0)
    {
        // FEBio restarts its augmentation count for each new solve, including retries.
        m_pressureUpdates = 0;
        m_growthRepeats = 0;
        m_lastAugmentIteration = 0;
    }

    // FEBio increments m_niter after calling Augment, so include this iteration.
    const int completedIterations = model.GetCurrentStep()->GetFESolver()->m_niter + 1;
    const int passIterations = completedIterations - m_lastAugmentIteration;
    m_lastAugmentIteration = completedIterations;

    // Inner loop: equilibrate pressure while the growth target stays fixed.
    if (!AugmentPressure(domain)) return false;

    // Outer loop: update growth and re-equilibrate at the same simulation time.
    return RepeatGrowth(domain, passIterations);
}

bool FEFSGAugment::AugmentPressure(FESolidDomain& domain)
{
    const auto& material = static_cast<const FEFSG&>(*domain.GetMaterial());

    double oldNorm = 0.0;
    double newNorm = 0.0;
    for (int i = 0; i < domain.Elements(); ++i)
    {
        auto& element = domain.Element(i);
        if (!element.isActive()) continue;

        for (int j = 0; j < element.GaussPoints(); ++j)
        {
            const auto& mp = *element.GetMaterialPoint(j);
            const auto& elastic = *mp.ExtractData<FEElasticMaterialPoint>();
            const auto& growth = *mp.ExtractData<GRMaterialPoint>();
            const double multiplier = growth.m_Lk + material.UJ(elastic.m_J, growth.m_J_star);
            oldNorm = std::hypot(oldNorm, growth.m_Lk);
            newNorm = std::hypot(newNorm, multiplier);
        }
    }

    const double change = newNorm > 1e-10 ? std::abs(newNorm - oldNorm) / newNorm : 0.0;
    feLog("FSG '%s': pressure norm = %.6g, change = %.6g, required = %.6g\n",
        m_domain.c_str(), newNorm, change, m_augtol);

    const bool capped = m_maxaug > 0 && m_pressureUpdates >= m_maxaug;
    const bool converged = capped || (change < m_augtol && m_pressureUpdates >= m_minaug);
    if (!converged)
    {
        ++m_pressureUpdates;
        for (int i = 0; i < domain.Elements(); ++i)
        {
            auto& element = domain.Element(i);
            if (!element.isActive()) continue;

            for (int j = 0; j < element.GaussPoints(); ++j)
            {
                auto& mp = *element.GetMaterialPoint(j);
                const auto& elastic = *mp.ExtractData<FEElasticMaterialPoint>();
                auto& growth = *mp.ExtractData<GRMaterialPoint>();
                growth.m_Lk += material.UJ(elastic.m_J, growth.m_J_star);
            }
        }
    }
    return converged;
}

bool FEFSGAugment::RepeatGrowth(FESolidDomain& domain, int passIterations)
{
    constexpr int minGrowthRepeats = 5;
    if (m_growthRepeats >= minGrowthRepeats && passIterations == 1)
    {
        feLog("FSG '%s': growth converged after %d repeats.\n", m_domain.c_str(), m_growthRepeats);
        return true;
    }

    ++m_growthRepeats;
    const double weight = std::min(m_growthRepeats * m_growthRelaxation, 1.0);
    double targetSum = 0.0;
    double previousSum = 0.0;
    double updatedSum = 0.0;
    int pointCount = 0;
    for (int i = 0; i < domain.Elements(); ++i)
    {
        auto& element = domain.Element(i);
        if (!element.isActive()) continue;
        for (int j = 0; j < element.GaussPoints(); ++j)
        {
            auto& growth = *element.GetMaterialPoint(j)->ExtractData<GRMaterialPoint>();
            previousSum += growth.m_J_star;
            growth.UpdateGrowth(weight);
            targetSum += growth.m_J_s[growth.sn];
            updatedSum += growth.m_J_star;
            ++pointCount;
        }
    }

    if (pointCount > 0)
    {
        feLog("FSG '%s': growth repeat %d, previous solve iterations = %d, J* weight = %.6g, "
              "Gauss-point means: Jtarget = %.9g, J*prev = %.9g, J* = %.9g\n",
            m_domain.c_str(), m_growthRepeats, passIterations, weight,
            targetSum / pointCount, previousSum / pointCount, updatedSum / pointCount);
    }
    else
    {
        feLog("FSG '%s': growth repeat %d, previous solve iterations = %d, J* weight = %.6g, "
              "no active Gauss points\n", m_domain.c_str(), m_growthRepeats, passIterations, weight);
    }

    m_pressureUpdates = 0;
    return false;
}
