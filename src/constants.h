#ifndef CONSTANTS_H_
#define CONSTANTS_H_

// SOURCE: 
// CODATA Task Group on Fundamental Constants, 2022 edition (became available on 20 May 2024)
// https://physics.nist.gov/cuu/Constants/

#define ALU           5.29177210903e-11                           // SI: m
#define Boltzmann     1.380649e-23                                // SI: J * K^(-1)
#define Hartree       4.3597447222071e-18                         // SI: J 
#define HTOCM         2.1947463136320e5                           // 1 Hartree in cm-1
#define HTOEV         27.211386245981                             // 1 Hartree in eV
#define ATU           2.4188843265857e-17                         // SI: s 
#define LightSpeed    2.99792458e8                                // SI: m / s
#define LightSpeed_cm 2.99792458e10                               // cm / s
#define ADIPMOMU      8.4783536255e-30                            // SI: C * m
#define EPSILON0      8.8541878128e-12                            // SI: F * m^(-1)
#define AMU           9.1093837139e-31                            // SI: kg
#define ADIPTODEBYE   2.541580                                    // atomic units of dipole -> Debye   

#define Planck        6.62607015e-34                              // SI: J * s^(-1)
#define HBar          1.054571817e-34                             // SI: J * s^(-1)
#define NL            2.686780111e25                              // SI: m^(-3)

#define kBinv_Hartree  (Hartree/Boltzmann)                         // to use as:  -V[a.u.]*`kBinv_Hartree`/T
#define VkT            (HkT / HTOCM)                               // to use as:  -V[cm-1]*`VkT`/T
    
#define BohrToAng 0.529177210903
#define TORR_TO_BAR (1.01325 / 760.0)

#define ZeroCoeff   (0.00361479637/(4.0*M_PI))
#define SecondCoeff 13856114.29344114

// This constant is also denoted as A
// MOMENT_SF_COEFF * \int_{-\infty}^{+\infty} J(\nu) * \nu^n d\nu -> cm^(-n-1) amagat^(-2)
#define Moment_SF_Coeff  ((8.0*M_PI*M_PI*M_PI)*NL*NL/3.0/HBar)

#define RAMTOAMU 1822.888485332

// M. Wang, G. Audi, F.G. Kondev, W.J. Huang, S. Naimi, X. Xu. The AME2016 atomic mass evaluation. Tables, graphs and references. 
// http://nuclearmasses.org/resources_folder/Wang_2017_Chinese_Phys_C_41_030003.pdf 
#define m_H  (1.007825032241 * RAMTOAMU)
#define m_D  (2.014101778114 * RAMTOAMU)
#define m_C  (12.000000000000 * RAMTOAMU)
#define m_N  (14.003074004460 * RAMTOAMU)
#define m_O  (15.994914619598 * RAMTOAMU)
#define m_Ar (39.9623831237 * RAMTOAMU)
#define m_He (4.00260325413 * RAMTOAMU)

#define m_H2O (m_O + 2.0 * m_H)
#define m_H2 (2.0 * m_H)
#define m_D2 (2.0 * m_D)
#define m_N2 (2.0 * m_N)
#define m_CO (m_C + m_O)
#define m_CO2 (m_C + 2.0 * m_O)
#define m_CH4 (m_C + 4.0 * m_H)

// A.  Rizzo, J. L. Cacheiro, B. F. Rodriguez, B. Jansik, T. B. Pedersen. Theoretical gas and dielectric second virial coefficients of CO-Ar.
// Molecular Physics, 2008, 106 (07), pp. 881-892. doi: 10.1080/00268970802001363   
// #define l_CO 2.132      // bohr
#define mu_CO 0.0481131 // e a0

// 19.05.2025. The length of CO is updated according to the rotational constant B = 57635.96828(12) MHz  
// from https://physics.nist.gov/PhysRefData/MolSpec/Diatomic/Html/Tables/CO.html 
//    double B_MHz = Planck/(8.0*M_PI*M_PI*II_CO*AMU*ALU*ALU) / 1e6; // MHz 
//    double B_cm = Planck/(8.0*M_PI*M_PI*II_CO*AMU*ALU*ALU) / LightSpeed_cm; // cm-1
//    [ B_cm = 1.92253e+00 cm-1 ]
#define l_CO 2.1370695550 
// The centrifugal distortion constant also taken from 
//   https://physics.nist.gov/PhysRefData/MolSpec/Diatomic/Html/Tables/CO.html 
// The raw value is in kHz and converted into cm-1 => 6.121e-06 cm-1 
#define D_CO (183.5058*1e3/LightSpeed_cm) // cm-1
// NIST also recommends the following value of dipole moment for CO:
//   mu(CO) = 0.10980(3) Debye whereas the Rizzo value in Debye is 0.12228 (>10% difference) 


// ? 
#define l_CO2 4.398
    
// zero-point vibrationally averaged value
// Source: J. Bendten and F. Rasmussen, Journal of Raman Spectroscopy, 2000, 31, 433-438  
// #define L_N2 2.078 
#define L_N2 2.07856749

// Source: K. P. Huber, G. Herzberg. Molecular Spectra and Molecular Structure. IV. Constants of Diatomic molecules, Springer, US, 1979
// did not found B0 but this value of L_H2 is mentioned in several works, e.g.:
// O. Denis-Alpizar, Y. Kalugina, T. Stoecklin, M. Hernandez Vera, F. lique, A new ab initio potential energy surface for the collisional excitation of HCN by para- and ortho-H2. J. Chem. Phys., 139, 224301, 2013.
// W. Rijks, P. E. S. Wormer, Correlated van der Waals coefficients for dimers consisting of He, Ne, H2, and N2. J. Chem. Phys., 88, 5704, 1988.
// #define l_H2 1.448736 

// Source: https://webbook.nist.gov/cgi/cbook.cgi?ID=C1333740&Mask=1000#Diatomic 
//  taken rotational constant B = 60.8530119 cm-1 and derived the bond length from it =>
#define l_H2 1.401130 // bohr
// The centrifugal distortion constant (De) taken from
//   https://webbook.nist.gov/cgi/cbook.cgi?ID=C1333740&Mask=1000#Diatomic 
#define D_H2 0.0471121 // cm-1
// The centrifugal distortion constant (De) taken from
//   https://webbook.nist.gov/cgi/cbook.cgi?ID=C7782390&Mask=1000 
#define D_D2 0.0114169 // cm-1

#define II_N2  (m_N / 2.0 * L_N2 * L_N2)
    
#define II_CO2 (m_O/2.0*l_CO2*l_CO2)
#define II_H2  (m_H/2.0*l_H2*l_H2)
#define II_D2  (m_D/2.0*l_H2*l_H2)     
#define II_CO  ((m_C * m_O)/(m_C + m_O)*l_CO*l_CO)

// Source: S. Albert, S. Bauerecker, V. Boudon, L. R. Brown, J. P. Champion, M. Loete, A. Nikitin, M. Quack, Chemical Physics, 2009, 356, 131-146.
// B0 = 5.241040019 cm-1 (page 8; Supplementary material)  
#define l_CH4 2.067354047786849 
// used in our quantum chemistry calculations for CH4-N2 and CH4-CO2
// there is a small inconsistency with B0 from (Albert, 2009)
// l_CH4 -> B0calc = 5.240957524426735
// using this l_CH4 for consistency with PES & IDS 


// source of formula: http://www.pci.tu-bs.de/aggericke/PC4e/exercises/Sol04.pdf 
#define II_CH4 (8.0/3.0 * m_H*l_CH4*l_CH4)
// Product of moments of inertia IIA * IIB * IIC = 33.27803 amu^3 A^6 (amu = unified atomic mass unit = RAM)
// this agrees with the value IIA * IIB * IIC = 33.27341 amu^3 A^6 provided in the
// Computational Chemistry Comparison and Benchmark DataBase (CCCBDB, Release 21, August 2020) by NIST 
// https://cccbdb.nist.gov/exp2x.asp?casno=74828&charge=0 

// Equilibrium geometry of rigid H2O (bohr) in the body-fixed frame: center of mass at the
// origin, C2 axis along z, molecule in the xz-plane, so the two H sit at (+-H_X, 0, H_Z).
// Corresponds to r(OH) = 1.8168 a0, angle(HOH) = 104.19 deg.
#define H2O_EQ_O_Z   0.124885194112977
#define H2O_EQ_H_X   1.433735871
#define H2O_EQ_H_Z  -0.991247728887023

// Principal moments of inertia of rigid H2O (a.u.), for the equilibrium geometry above.
// These are the values used in the &MONOMER blocks of the H2O-H2O and H2O-Ar configs.
#define II_H2O_A 4065.15542327822
#define II_H2O_B 11618.1179974822
#define II_H2O_C 7552.96257420394

#endif // CONSTANTS_H_

/*
 *  Copyright (C) 2026 A.Finenko & D.Chistikov 
 *  Distributed under the GNU General Public License, version 3
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program. If not, see <http://www.gnu.org/licenses/>.
 */       
       
