#include "FEFSG.h"

#include <FECore/FEAnalysis.h>
#include <FECore/FEModel.h>

#include <stdexcept>

void FEFSGHistory::Cohort::Serialize(DumpStream& ar, int constituents)
{
    ar & time & deformation;
    for (int i = 0; i < constituents; ++i)
        ar & production[i] & degradation[i];
}

void FEFSGHistory::BeginIncrement(int previousSlot, int slot, double time, double maxAge)
{
    if (slot == 0)
    {
        m_preload.time = time;
        m_trial = m_preload;
        return;
    }

    if (slot != previousSlot)
    {
        // FEBio advances the slot only after acceptance. A cutback restores the earlier dump.
        if (previousSlot > 0) m_accepted.push_back(m_trial);
        m_trial = m_preload;
    }
    m_trial.time = time;

    // Keep complete intervals inside the age window, matching the fixed-array cutoff.
    const double cutoff = time - maxAge;
    while (!m_accepted.empty() && m_accepted.front().time < cutoff)
        m_accepted.pop_front();
    m_includePreload = m_preload.time >= cutoff;
}

std::size_t FEFSGHistory::OlderCount() const
{
    return m_accepted.size() + (m_includePreload ? 1 : 0);
}

const FEFSGHistory::Cohort& FEFSGHistory::Older(std::size_t offset) const
{
    if (offset == m_accepted.size()) return m_preload;
    return m_accepted[m_accepted.size() - 1 - offset];
}

void FEFSGHistory::Serialize(DumpStream& ar, int constituents)
{
    m_preload.Serialize(ar, constituents);
    m_trial.Serialize(ar, constituents);
    ar & m_includePreload;

    int count = static_cast<int>(m_accepted.size());
    ar & count;
    if (ar.IsLoading())
    {
        if (count < 0) throw std::runtime_error("Invalid FSG cohort count in restart dump.");
        m_accepted.resize(count);
    }
    for (auto& cohort : m_accepted)
        cohort.Serialize(ar, constituents);
}

void GRMaterialPoint::Serialize(DumpStream& ar)
{
    FEMaterialPointData::Serialize(ar);

    constexpr int rollingHistoryFormat = 0x46534701;
    int format = rollingHistoryFormat;
    ar & format;
    if (format != rollingHistoryFormat)
        throw std::runtime_error("Unsupported FSG history dump format. Start from the FEBio input file.");

    ar & sn;
    ar & m_nconstituents;
    ar & K_delta_tauw;
    ar & K_delta_sigma & K_p_delta_sigma & K_d_delta_sigma;
    ar & sigma_inv_h;
    ar & sigma_inv_curr;
    ar & rho_hat_h;
    ar & m_constituents;
    m_history.Serialize(ar, m_nconstituents);
    ar & m_targetJacobian;
    ar & ups_infl_p;
    ar & ups_infl_d;
    ar & CB;
    ar & CS;
    ar & bar_tauw_curr;
    ar & bar_tauw_h;
    ar & lambda_m;
    ar & lambda_0;
    ar & T_act;
    ar & k_act;
    ar & m_sigma;
    ar & m_F_curr;
    ar & m_J_curr;
    ar & m_J_star & m_Lk;
    ar & m_max_fiber_age & lambda_m_act & m_W & m_CC;
}

void GRMaterialPoint::Update(const FETimeInfo& timeInfo)
{
    const int previousSlot = sn;
    sn = timeInfo.timeStep;
    for (int i = 0; i < m_model.GetCurrentStepIndex(); ++i)
        sn += m_model.GetStep(i)->m_ntimesteps;

    m_history.BeginIncrement(previousSlot, sn, timeInfo.currentTime, m_max_fiber_age);
    if (sn != previousSlot)
    {
        m_targetJacobian = 1.0;
        ups_infl_p = ups_infl_d = 0.0;
        for (int i = 0; i < m_nconstituents; ++i)
        {
            auto& constituent = m_constituents[i];
            constituent.rhoR_alpha = constituent.rhoR_alpha_h;
            constituent.epsilonR_alpha = constituent.epsilon_alpha = constituent.phi_alpha;
        }
    }
    if (sn > 0 && previousSlot == 0)
    {
        // The first growth update uses the converged preload stress as its reference.
        sigma_inv_h = ExtractData<FEElasticMaterialPoint>()->m_s.tr();
    }
    UpdateGrowth(0.0);
    FEMaterialPointData::Update(timeInfo);
}
