//#include "stdafx.h"
#include "FEFSG.h"
#include <FECore/log.h>
#include <cmath>
#include <FECore/units.h>
#include <FECore/FEAnalysis.h>                  // to get end time
#include <FECore/FEModel.h>                     // to get current time
#include <iostream>                             // to use cin.get()
#include <sstream>
#include <limits>
#include <fstream>
#include <algorithm>  // Include for std::count
#include <iterator>   // Include for std::istreambuf_iterator

// define the material parameters
BEGIN_FECORE_CLASS(FEFSG, FEElasticMaterial)
    ADD_PARAMETER(m_K, FE_RANGE_GREATER(0.0), "k")->setUnits(UNIT_PRESSURE);
    ADD_PARAMETER(m_npmodel, FE_RANGE_CLOSED(0, 3), "pressure_model")
        ->setEnums("default\0NIKE3D\0Abaqus\0Abaqus (GOH)\0");
    ADD_PARAMETER(m_elastin_injury_val      , FE_RANGE_GREATER_OR_EQUAL(0.0), "elastin_injury_val");
    ADD_PARAMETER(m_crosslinking_injury_val      , FE_RANGE_GREATER_OR_EQUAL(0.0), "crosslinking_injury_val");
    ADD_PARAMETER(m_mechanosensing_injury_val      , FE_RANGE_GREATER_OR_EQUAL(0.0), "mechanosensing_injury_val");
    ADD_PARAMETER(m_production_mechanosensitivity_injury_val      , FE_RANGE_GREATER_OR_EQUAL(0.0), "production_mechanosensitivity_injury_val");
    ADD_PARAMETER(m_degradation_mechanosensitivity_injury_val      , FE_RANGE_GREATER_OR_EQUAL(0.0), "degradation_mechanosensitivity_injury_val");
    ADD_PARAMETER(m_mechanoregulation_injury_val      , FE_RANGE_GREATER_OR_EQUAL(0.0), "mechanoregulation_injury_val");
    ADD_PARAMETER(e_r , "e_r");
    ADD_PARAMETER(e_t , "e_t");
    ADD_PARAMETER(e_z , "e_z");
END_FECORE_CLASS();

// define the material parameters
FEFSG::FEFSG(FEModel* pfem) : FEElasticMaterial(pfem)
{
    m_elastin_injury_val = 0;
    m_crosslinking_injury_val = 0;
    m_mechanosensing_injury_val = 0;
    m_mechanoregulation_injury_val = 0;
    m_production_mechanosensitivity_injury_val = 0;
    m_degradation_mechanosensitivity_injury_val = 0;
    e_r = vec3d(1,0,0);
    e_t = vec3d(0,1,0);
    e_z = vec3d(0,0,1);
}

FEMaterialPointData* GRMaterialPoint::Copy()
{
    GRMaterialPoint* pt = new GRMaterialPoint(*this);
    if (m_pNext) pt->m_pNext = m_pNext->Copy();
    return pt;
}

void GRMaterialPoint::Init()
{
    FEMaterialPointData::Init();

    sn = 0;
    K_delta_tauw = 0.0;
    K_delta_sigma = 0.0;
    K_p_delta_sigma = 0.0;
    K_d_delta_sigma = 0.0;
    sigma_inv_h = 0.0;
    sigma_inv_curr = 0.0;
    rho_hat_h = 0.0;
    CB = 0.0;
    CS = 0.0;
    bar_tauw_curr = 0.0;
    bar_tauw_h = 0.0;
    lambda_m = 0.0;
    lambda_0 = 0.0;
    lambda_m_act = 1.0;
    T_act = 0.0;
    k_act = 0.0;
    m_W = 0.0;
    m_sigma = mat3ds(0.0);
    m_F_curr = mat3d(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0);
    m_J_curr = 1.0;
    m_J_star = 1.0;
    m_Lk = 0.0;
    m_CC = tens4ds(0.0);
    m_max_fiber_age = 0.0;


    m_history = FEFSGHistory{};
    m_targetJacobian = 1.0;
    ups_infl_p = ups_infl_d = 0.0;

    // Hardcoded filename as a string variable
    std::string filename = "configuration.txt";

    std::ifstream inputFile(filename);
    if (!inputFile.is_open()) {
        std::cerr << "Error opening file: " << filename << std::endl;
        return;
    }

    // Read non-vector values from the first line
    inputFile >> m_max_fiber_age >> rho_hat_h >> bar_tauw_h >> sigma_inv_h >> K_delta_tauw >> K_delta_sigma >> k_act >> lambda_0 >> lambda_m >> CB >> CS >> T_act;

    sigma_inv_curr = sigma_inv_h;
    bar_tauw_curr = bar_tauw_h;

    // Determine the number of lines in the file (excluding the first line)
    std::string line;
	m_nconstituents = 0;

while (std::getline(inputFile, line)) {
    // Check if line contains anything besides whitespace
    bool hasContent = std::any_of(line.begin(), line.end(),
        [](unsigned char c) {
            return !std::isspace(c);
        });

    if (hasContent) {
        ++m_nconstituents;
    }
}

if (m_nconstituents > MAX_CONSTITUENTS) {
    std::cerr << "Too many constituents for simulation. Edit plugin if you want more. "
              << filename << std::endl;
    return;
}


    // Move the file pointer back to the beginning
    inputFile.clear();
    inputFile.seekg(0, std::ios::beg);

    // Skip the first line
    inputFile.ignore(std::numeric_limits<std::streamsize>::max(), '\n');

    // Read values for each constituent
    for (int i=0; i<m_nconstituents; ++i) {
        inputFile >> m_constituents[i].m_degradable >> m_constituents[i].m_inflammatory >> m_constituents[i].m_active >> m_constituents[i].m_polymer
                  >> m_constituents[i].c1_alpha_h >> m_constituents[i].c2_alpha_h >> m_constituents[i].eta_alpha_h >> m_constituents[i].g_alpha_h
                  >> m_constituents[i].g_alpha_r >> m_constituents[i].g_alpha_theta >> m_constituents[i].g_alpha_z >> m_constituents[i].phi_alpha
                  >> m_constituents[i].k_alpha_h >> m_constituents[i].K_tauw_p_alpha_h >> m_constituents[i].K_sigma_p_alpha_h
                  >> m_constituents[i].K_tauw_d_alpha_h >> m_constituents[i].K_sigma_d_alpha_h;

        m_constituents[i].eta_alpha_h = m_constituents[i].eta_alpha_h * PI / 180.0;
        m_constituents[i].rho_hat_alpha_h = rho_hat_h;
        m_constituents[i].rhoR_alpha_h = m_constituents[i].phi_alpha * rho_hat_h;

        m_constituents[i].c1_alpha = m_constituents[i].c1_alpha_h;
        m_constituents[i].c2_alpha = m_constituents[i].c2_alpha_h;
        m_constituents[i].g_alpha = m_constituents[i].g_alpha_h;


        auto& constituent = m_constituents[i];
        auto& preload = m_history.Preload();
        preload.production[i] = constituent.k_alpha_h * constituent.rhoR_alpha_h;
        preload.degradation[i] = constituent.k_alpha_h;
        constituent.rhoR_alpha = constituent.rhoR_alpha_h;
        constituent.epsilonR_alpha = constituent.epsilon_alpha = constituent.phi_alpha;
    }
    m_history.Trial() = m_history.Preload();

    // Close the file
    inputFile.close();

}

bool FEFSG::Init()
{
    if (m_K <= 0.0)
    {
        feLogError("FSG bulk modulus k must be positive.");
        return false;
    }
    auto& model = *GetFEModel();
    for (int i = 0; i < model.Steps(); ++i)
    {
        const double stepSize = model.GetStep(i)->m_dt0;
        if (!(stepSize > 0.0) || !std::isfinite(stepSize))
        {
            feLogError("FSG requires a positive, finite FEBio step_size.");
            return false;
        }
    }

    return FEElasticMaterial::Init();
}

FEMaterialPointData* FEFSG::CreateMaterialPointData() 
{ 
    return new GRMaterialPoint(new FEElasticMaterialPoint, *GetFEModel());
}

void GRMaterialPoint::UpdateGrowth(double weight)
{
    sigma_inv_curr = ExtractData<FEElasticMaterialPoint>()->m_s.tr();
    if (sn == 0) return;

    update_kinetics(sn);
    m_J_star += weight * (m_targetJacobian - m_J_star);
    m_history.Trial().deformation = m_F_curr;
}

void FEFSG::DevStressTangent(FEMaterialPoint& mp, mat3ds& devstress, tens4ds& devtangent)
{       

    // The FEMaterialPoint classes are stored in a linked list. The specific material
    // point data needed by this function can be accessed using the ExtractData member.
    // In this case, we want to FEElasticMaterialPoint data since it stores the deformation
    // information that is needed to evaluate the stress.
    FEElasticMaterialPoint& et = *mp.ExtractData<FEElasticMaterialPoint>();
    GRMaterialPoint& pt = *mp.ExtractData<GRMaterialPoint>();

    // We'll need the deformation gradient and its determinant in this function.
    // Note that we don't take the determinant of F directly (using mat3d::det)
    // but instead use the m_J member variable of FEMaterialPoint.
    const mat3d &F = et.m_F;
    const double J = et.m_J;
    const int sn = pt.sn;

    const vec3d X = mp.m_r0;
    pt.bar_tauw_curr = 1/(pow(sqrt(pow(mp.m_r0(0),2) + pow(mp.m_r0(1),2)),3));

    // Evaluate the distortional deformation gradient
    mat3d F_bar = F*pow(J / pt.m_J_star, -1. / 3.);

    // push deformation gradient to local coordinates
    mat3d Q = mat3d(e_r(mp), e_t(mp), e_z(mp));

    if (sn > 0){
        pt.K_delta_sigma = m_mechanosensing_injury_val(mp);
        pt.K_p_delta_sigma = m_production_mechanosensitivity_injury_val(mp);
        pt.K_d_delta_sigma = m_degradation_mechanosensitivity_injury_val(mp);
        pt.m_constituents[0].c1_alpha = pt.m_constituents[0].c1_alpha_h*(1.0 - m_elastin_injury_val(mp));

        //Loop through each constituent to update its mass density
        for  (int alpha=2; alpha<pt.m_nconstituents; ++alpha) {
            pt.m_constituents[alpha].c1_alpha = pt.m_constituents[alpha].c1_alpha_h*(1.0 - m_crosslinking_injury_val(mp));
            pt.m_constituents[alpha].g_alpha = pt.m_constituents[alpha].g_alpha_h*(1.0 - m_mechanoregulation_injury_val(mp));
        }

    }

    pt.m_F_curr = Q.transpose() * F_bar * Q;
    pt.m_J_curr = J;

    // calculate the stress as a sum of deviatoric stress and pressure
    pt.update_sigma(sn);

    mat3ds sbar = (Q * pt.m_sigma * Q.transpose()).sym();

    devstress = sbar.dev();

    const mat3dd  I(1.0);
    const tens4ds IxI = dyad1s(I);
    const tens4ds IoI = dyad4s(I);

    tens4ds cbar = pt.m_CC.pp(Q);

    devtangent = cbar - 1./3.*(ddots(cbar, IxI) - IxI*(cbar.tr()/3.))
    + 2./3.*((IoI-IxI/3.)*sbar.tr()-dyad1s(sbar.dev(),I));


    et.m_v.x = pt.m_targetJacobian;                // Target volume
    et.m_v.y = m_elastin_injury_val(mp);    // Aneurysm injuryy
    et.m_v.z = pt.m_W;

    et.m_a.x = pt.m_CC(0,0,0,0) + 2.0 *  pt.m_sigma(0,0);     // Radial stiffness    
    et.m_a.y = pt.m_CC(1,1,1,1) + 2.0 *  pt.m_sigma(1,1);     // Circumfrential stiffness    
    et.m_a.z = pt.m_CC(2,2,2,2) + 2.0 *  pt.m_sigma(2,2);     // Axial stiffness

}

void GRMaterialPoint::update_kinetics(int sn) {

    //Differences in current mechanical state from the reference state
    //Stress invariant
    double delta_sigma = (sigma_inv_curr / sigma_inv_h) - 1;

    //Wall shear stress
    //TODO implement shear stress
    double delta_tauw = 1;

    //Initialize pars for looping later
    double K_sigma_p = 0, K_tauw_p = 0, K_sigma_d = 0, K_tauw_d = 0;
    double upsilon_p = 0, upsilon_d = 0;

    double k_alpha_s = 0;
    double mR_alpha_s = 0;
    double rhoR_alpha_calc = 0;

    double mq_0 = 0, mq_1 = 0, mq_2;
    double q_0 = 0, q_1 = 0, q_2;
    double k_0 = 0, k_1 = 0, k_2;
    double rhoR_alpha_s = 0;
    double J_s = 0;

    auto& trial = m_history.Trial();

    //Loop through each constituent to update its mass density
    for  (int alpha=0; alpha<m_nconstituents; ++alpha) {

        if (sn > 0 && m_constituents[alpha].m_degradable) {

            if (m_constituents[alpha].m_inflammatory == 0) {

                //Get the gains for the current constituent
                K_sigma_p = m_constituents[alpha].K_sigma_p_alpha_h;
                K_tauw_p = m_constituents[alpha].K_tauw_p_alpha_h;

                K_sigma_d = m_constituents[alpha].K_sigma_d_alpha_h;
                K_tauw_d = m_constituents[alpha].K_tauw_d_alpha_h;

                //Update the stimulus functions for each constituent
                upsilon_p = 1 + (1 - K_p_delta_sigma) * K_sigma_p * delta_sigma - K_tauw_p * delta_tauw;
                //if (upsilon_p < 0.1) {
                //    upsilon_p = 0.1;
                //}

                upsilon_d = 1 + (1 - K_d_delta_sigma) * K_sigma_d * pow(delta_sigma, 2) + K_tauw_d * pow(delta_tauw, 2);

                rhoR_alpha_calc = m_constituents[alpha].rhoR_alpha;

                /* FOR TEVG
                if (m_constituents[alpha].rhoR_alpha <= m_constituents[alpha].rhoR_alpha_h) {
                    rhoR_alpha_calc = m_constituents[alpha].rhoR_alpha_h;
                }
                else {
                    rhoR_alpha_calc = m_constituents[alpha].rhoR_alpha;
                }
                */
            }
            else {

                upsilon_p = ups_infl_p;
                upsilon_d = 1 + ups_infl_d;

                rhoR_alpha_calc = m_constituents[alpha].rhoR_alpha_h;

            }

            //Make sure productions don't become negative
            upsilon_p = (upsilon_p > 0)* upsilon_p;
            upsilon_d = (upsilon_d > 0)* upsilon_d;

            //Reset these to zero for each constituent
            k_alpha_s = 0;
            mR_alpha_s = 0;
            rhoR_alpha_s = 0;

            //Update kinetic values for the current time
            k_alpha_s = m_constituents[alpha].k_alpha_h * upsilon_d;
            
            mR_alpha_s = m_constituents[alpha].k_alpha_h * rhoR_alpha_calc * upsilon_p; //rhoR_alpha_h[alpha];
            trial.degradation[alpha] = k_alpha_s;
            trial.production[alpha] = mR_alpha_s;

            k_2 = trial.degradation[alpha];
            q_2 = 1.0;
            mq_2 = trial.production[alpha] * q_2;

            //loop through and update constituent densities from previous time points
            //starting from the current time point and counting down is more efficient
            double newerTime = trial.time;
            for (std::size_t i = 0; i < m_history.OlderCount(); ++i) {
                const auto& cohort = m_history.Older(i);
                const double interval = newerTime - cohort.time;
                newerTime = cohort.time;

                //Trapazoidal rule     
                k_1 = cohort.degradation[alpha];
                q_1 = exp(-(k_2 + k_1) * interval / 2) * q_2;
                mq_1 = cohort.production[alpha] * q_1;

                rhoR_alpha_s += (mq_2 + mq_1) * interval / 2;

                k_2 = k_1;
                q_2 = q_1;
                mq_2 = mq_1;

            }

            //Account for the cohort of material present initially
            if (m_history.IncludesPreload()) {
                rhoR_alpha_s += m_constituents[alpha].rhoR_alpha_h * q_1;
            }

            //Update referential volume fraction
            m_constituents[alpha].epsilonR_alpha = rhoR_alpha_s / m_constituents[alpha].rho_hat_alpha_h;
            J_s += m_constituents[alpha].epsilonR_alpha;
        }
        else {

            //Precalculate maintenance or loss of constituents not produced
            rhoR_alpha_s = m_constituents[alpha].rhoR_alpha;
            m_constituents[alpha].epsilonR_alpha = rhoR_alpha_s / m_constituents[alpha].rho_hat_alpha_h;
            J_s += m_constituents[alpha].epsilonR_alpha;
        }

        m_constituents[alpha].rhoR_alpha = rhoR_alpha_s;

    }
    //Update spatial volume fractions
    for  (int alpha=0; alpha<m_nconstituents; ++alpha) {
        m_constituents[alpha].epsilon_alpha = m_constituents[alpha].epsilonR_alpha / J_s;
    }

    m_targetJacobian = J_s;

}

void GRMaterialPoint::update_sigma(int sn) {

    //Find the current deformation gradient
    mat3d F_s = m_F_curr;
    mat3ds C_s = (F_s.transpose()*F_s).sym();
    mat3d F_tau;
    mat3ds C_tau;

    //Local active variables
    double lambda_act = 0;
    double lambda_act_1 = 0;
    double lambda_act_2 = 0;

    //Stiffness tensor
    tens4ds CC(0.0);
    tens4ds hat_CC_1(0.0);
    tens4ds hat_CC_2(0.0);

    //Stress tensors
    mat3ds sigma(0);
    mat3ds hat_sigma_1(0);
    mat3ds hat_sigma_2(0);

    //Energy doubles
    double W = 0.0;
    double hat_W_1 = 0.0;
    double hat_W_2 = 0.0;

    //For active stress
    double q_act_1 = 0, q_act_2 = 0;

    //Integration variables
    //For mass
    double mq_1 = 0, mq_2 = 0;
    double q_1 = 1.0, q_2 = 1.0;
    double k_1 = 0, k_2 = 0;

    const auto& trial = m_history.Trial();

    for  (int alpha=0; alpha<m_nconstituents; ++alpha) {

        //Trapz rule allows for fast heredity integral evaluation
        k_2 = trial.degradation[alpha];
        q_2 = 1.0;
        mq_2 = trial.production[alpha];

        F_tau = trial.deformation;
        C_tau = (F_tau.transpose()*F_tau).sym();

        //Find active radius from current cohort
        if (m_constituents[alpha].m_active == 1) {
            lambda_act_2 = trial.deformation(1, 1);
            q_act_2 = 1.0;
        }

        m_constituents[alpha].constitutive(F_s, F_tau, hat_W_2, hat_sigma_2, hat_CC_2);
        hat_W_2     = (1. / m_J_curr) * hat_W_2;
        hat_sigma_2 = (1. / m_J_curr) * hat_sigma_2;
        hat_CC_2    = (1. / m_J_curr) * hat_CC_2;

        //Check if during G&R or at initial time point
        if (sn > 0 && m_constituents[alpha].m_degradable) {

            double newerTime = trial.time;
            for (std::size_t i = 0; i < m_history.OlderCount(); ++i) {
                const auto& cohort = m_history.Older(i);
                const double interval = newerTime - cohort.time;
                newerTime = cohort.time;

                //Find 1st intermediate kinetics
                k_1 = cohort.degradation[alpha];
                q_1 = exp(-(k_2 + k_1) * interval / 2) * q_2;
                mq_1 = cohort.production[alpha] * q_1;

                F_tau = cohort.deformation;
                C_tau = (F_tau.transpose()*F_tau).sym();

                //Find intermediate active state
                if (m_constituents[alpha].m_active == 1) {
                    lambda_act_1 = cohort.deformation(1, 1);
                    q_act_1 = exp(-k_act * interval) * q_act_2;
                }

                m_constituents[alpha].constitutive(F_s, F_tau, hat_W_1, hat_sigma_1, hat_CC_1);
                hat_W_1     = (1. / m_J_curr) * hat_W_1;
                hat_sigma_1 = (1. / m_J_curr) * hat_sigma_1;
                hat_CC_1    = (1. / m_J_curr) * hat_CC_1;

                // Add integration contribution
                W     += (mq_2 * hat_W_2 + mq_1 * hat_W_1) / m_constituents[alpha].rho_hat_alpha_h * interval / 2;
                sigma += (mq_2 * hat_sigma_2 + mq_1 * hat_sigma_1) / m_constituents[alpha].rho_hat_alpha_h * interval / 2;
                CC    += (mq_2 * hat_CC_2    + mq_1 * hat_CC_1)    / m_constituents[alpha].rho_hat_alpha_h * interval / 2;

                //Store active vars for next iteration
                //Find intermediate active state
                if (m_constituents[alpha].m_active == 1) {
                    lambda_act += k_act * (q_act_2 * lambda_act_2 + q_act_1 * lambda_act_1) * interval / 2;
                    lambda_act_2 = lambda_act_1;
                    q_act_2 = q_act_1;
                }

                //Store intermediate kinetics for next iteration
                k_2 = k_1;
                q_2 = q_1;
                mq_2 = mq_1;

                //Store intermediate stress and stiffness for next iteration
                hat_W_2     = hat_W_1;
                hat_sigma_2 = hat_sigma_1;
                hat_CC_2    = hat_CC_1;

            }

            // Add in the stress and stiffness contributions of the initial material
            if (m_history.IncludesPreload()) {
                W += m_constituents[alpha].rhoR_alpha_h
                    / m_constituents[alpha].rho_hat_alpha_h * q_1 * hat_W_1;

                sigma += m_constituents[alpha].rhoR_alpha_h
                    / m_constituents[alpha].rho_hat_alpha_h * q_1 * hat_sigma_1;

                CC += m_constituents[alpha].rhoR_alpha_h
                    / m_constituents[alpha].rho_hat_alpha_h * q_1 * hat_CC_1;

                if (m_constituents[alpha].m_active == 1) {
                    lambda_act += m_history.Preload().deformation(1, 1) * q_act_1;
                }
            }

        }
        //Initial time point and constituents with prescribed degradation profiles
        else {
            F_tau  = m_history.Preload().deformation;

            m_constituents[alpha].constitutive(F_s, F_tau, hat_W_2, hat_sigma_2, hat_CC_2);
            hat_W_2     = (1. / m_J_curr) * hat_W_2;
            hat_sigma_2 = (1. / m_J_curr) * hat_sigma_2;
            hat_CC_2    = (1. / m_J_curr) * hat_CC_2;

            // Add in stress and stiffness contributions
            W += m_constituents[alpha].rhoR_alpha /
                m_constituents[alpha].rho_hat_alpha_h * hat_W_2;

            // Add in stress and stiffness contributions
            sigma += m_constituents[alpha].rhoR_alpha /
                m_constituents[alpha].rho_hat_alpha_h * hat_sigma_2;                

            CC += m_constituents[alpha].rhoR_alpha /
                m_constituents[alpha].rho_hat_alpha_h * hat_CC_2;

            lambda_act = lambda_act_2;
        }


        if (m_constituents[alpha].m_active == 1) {

            lambda_m_act = trial.deformation(1, 1)/lambda_act;

            // Copy the local element basis directions to n
            vec3d n[2];
            n[0].x = 0; n[0].y = 1; n[0].z = 0;
            n[1].x = 0; n[1].y = 0; n[1].z = 1;
            // Evaluate the structural direction in the current configuration
            vec3d ar,a;
            double eta_alpha_curr = m_constituents[alpha].eta_alpha_h;
            double cg = cos(eta_alpha_curr); double sg = sin(eta_alpha_curr);
            ar = n[0]*sg + n[1]*cg;
            ar = ar/(trial.deformation*ar).norm();
            a = trial.deformation*ar;

            mat3ds h0 = dyad(a);

            //Find active stress contribtion
            //add in initial active stress radius contribution
            double phismc = m_constituents[alpha].rhoR_alpha / m_constituents[alpha].rho_hat_alpha_h / m_J_curr;
            double C = CB - CS * (bar_tauw_curr / bar_tauw_h - 1);

            mat3ds  sigma_act_mat = h0 * phismc * T_act * (1 - exp(-pow(C, 2))) * lambda_m_act * (1.0-pow((lambda_m-lambda_m_act)/(lambda_m-lambda_0),2));
            //tens4ds CC_act_mat = dyad1s(h0) * phismc * T_act * (1 - exp(-pow(C, 2))) * lambda_m_act * (1.0-pow((lambda_m-lambda_m_act)/(lambda_m-lambda_0),2));

            sigma += sigma_act_mat;
            //CC += CC_act_mat;

        }

    }

    m_W = W;
    m_sigma = sigma;
    m_CC = CC;

    return;
}

