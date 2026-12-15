#pragma once

#include <FECore/mat3d.h>

#include <array>
#include <cstddef>
#include <deque>

class DumpStream;

class FEFSGHistory
{
public:
    static constexpr int MaxConstituents = 6;

    struct Cohort
    {
        double time = 0.0;
        mat3d deformation{1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
        std::array<double, MaxConstituents> production{};
        std::array<double, MaxConstituents> degradation{};

        void Serialize(DumpStream& ar, int constituents);
    };

    void BeginIncrement(int previousSlot, int slot, double time, double maxAge);
    void Serialize(DumpStream& ar, int constituents);

    Cohort& Preload() { return m_preload; }
    const Cohort& Preload() const { return m_preload; }
    Cohort& Trial() { return m_trial; }
    const Cohort& Trial() const { return m_trial; }
    bool IncludesPreload() const { return m_includePreload; }
    std::size_t OlderCount() const;
    const Cohort& Older(std::size_t offset) const;

private:
    Cohort m_preload;
    Cohort m_trial;
    std::deque<Cohort> m_accepted;
    bool m_includePreload = true;
};
