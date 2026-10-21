#include "ai_ids_h2ar_meyer.hpp"

constexpr size_t AI_IDS_h2_ar_meyer::index(const int l, const int m) {
    return l * (l + 1) / 2 + m;
} 

void AI_IDS_h2_ar_meyer::init() {
    size_t size_bond = gsl_sf_legendre_array_n(lmax_bond);
    size_t size_h2 = gsl_sf_legendre_array_n(lmax_h2);

    LegP.resize(size_bond);
    LegP1.resize(size_h2);

    IDS_INITIALIZED = true;
}

Eigen::Vector3d AI_IDS_h2_ar_meyer::dipole_vector_01(std::vector<double> const& q) {
    
    assert(q.size() == 5 && "ERROR: length of coordinate vector != 5");
    assert(IDS_INITIALIZED && "ERROR: IDS is not initialized");
    
    double R = q[0];
    double Phi = q[1];
    double Theta = q[2];
    
    double cosT = std::cos(Theta);
    gsl_sf_legendre_array_e(norm, lmax_bond, cosT, csphase, &LegP[0]);

    double t1, t2, t3;

    t1 = R * R;
    t2 = R * t1;
    t1 = -0.33443999999999999998e-2 * exp((-0.94e-1 * R - 0.760e0) * R + 0.7944e1) * t2 * pow(t1, 2) + 0.27884599999999999998e3;
    t2 = 0.1e1 / R;
    t3 = pow(t2, 2);
    t2 = t2 * t3;
    t2 = t2 * pow(t3, 2);
    t3 = t1 * LegP[index(1, 1)];

    return Eigen::Vector3d{
        t3 * cos(Phi) * t2,
        t3 * sin(Phi) * t2,
        -0.10000000000000000001e1 * t1 * cosT * t2
    };
}

Eigen::Vector3d AI_IDS_h2_ar_meyer::dipole_vector_21(std::vector<double> const& q) {
    
    assert(q.size() == 5 && "ERROR: length of coordinate vector != 5");
    assert(IDS_INITIALIZED && "ERROR: IDS is not initialized");
    
    double R = q[0];
    double Phi = q[1];
    double Theta = q[2];
    double phi1 = q[3];
    double theta1 = q[4];
    
    double cosT = std::cos(Theta);
    gsl_sf_legendre_array_e(norm, lmax_bond, cosT, csphase, &LegP[0]);
    
    double cos_theta1 = std::cos(theta1);
    gsl_sf_legendre_array_e(norm, lmax_h2, cos_theta1, csphase, &LegP1[0]);

    double t1, t2, t3, t4, t5, t6, t7, t8, t9, t10, t11, t12;

    t1 = LegP1[index(2, 2)];
    t2 = 2 * phi1;
    t3 = cos(t2);
    t4 = LegP[index(1, 1)];
    t5 = cos(Phi);
    t2 = sin(t2);
    t6 = sin(Phi);
    t7 = cos(phi1);
    t8 = LegP1[index(2, 0)];
    t9 = 0.10610844358485332150e-2 * t8;
    t10 = 0.10610844358485332152e-2 * LegP1[index(2, 1)];
    t11 = exp((0.32e-1 * R - 0.1959e1) * R + 0.10602e2);
    t12 = sin(phi1);
    
    return Eigen::Vector3d{
        (-0.53054221792426660758e-3 * t1 * t4 * (t2 * t6 + t3 * t5) + t9 * t4 * t5 - t10 * t7 * cosT) * t11,
        (t4 * (t9 * t6 + (-0.53054221792426660758e-3 * t2 * t5 + 0.53054221792426660758e-3 * t3 * t6) * t1) - t10 * t12 * cosT) * t11,
        (0.21221688716970664302e-2 * t8 * cosT + t10 * (t12 * t6 + t5 * t7) * t4) * t11
    };
}

Eigen::Vector3d AI_IDS_h2_ar_meyer::dipole_vector_23(std::vector<double> const& q) {
    
    assert(q.size() == 5 && "ERROR: length of coordinate vector != 5");
    assert(IDS_INITIALIZED && "ERROR: IDS is not initialized");
    
    double R = q[0];
    double Phi = q[1];
    double Theta = q[2];
    double phi1 = q[3];
    double theta1 = q[4];
    
    double cosT = std::cos(Theta);
    gsl_sf_legendre_array_e(norm, lmax_bond, cosT, csphase, &LegP[0]);
    
    double cos_theta1 = std::cos(theta1);
    gsl_sf_legendre_array_e(norm, lmax_h2, cos_theta1, csphase, &LegP1[0]);

    double t1, t2, t3, t4, t5, t6, t7, t8, t9, t10, t11, t12, t13, t14, t15, t16, t17, t18, t19, t20, t21, t22, t23, t24, t25, t26;

    t1 = 2 * phi1;
    t2 = cos(t1);
    t3 = cos(Phi);
    t1 = sin(t1);
    t4 = sin(Phi);
    t5 = t1 * t4 + t2 * t3;
    t6 = R * R;
    t6 = pow(t6, 2);
    t7 = LegP[index(3, 1)];
    t8 = 3 * Phi;
    t9 = cos(t8);
    t8 = sin(t8);
    t10 = t1 * t8 + t2 * t9;
    t11 = LegP[index(3, 3)];
    t12 = LegP1[index(2, 2)];
    t13 = cos(phi1);
    t14 = 2 * Phi;
    t15 = cos(t14);
    t16 = sin(phi1);
    t14 = sin(t14);
    t17 = t13 * t15 + t14 * t16;
    t18 = LegP[index(3, 2)];
    t19 = LegP[index(3, 0)];
    t20 = LegP1[index(2, 1)];
    t21 = LegP1[index(2, 0)];
    t22 = -0.46124513005559202325e-3 * t21 * t7;
    t23 = exp((-0.41e-1 * R - 0.930e0) * R + 0.7056e1);
    t24 = -0.53110451262753674074e1 * t21 * t7;
    t25 = t1 * t3 - t2 * t4;
    t8 = t1 * t9 - t2 * t8;
    t9 = -t13 * t14 + t15 * t16;
    t26 = t13 * t3 + t16 * t4;
    t1 = t1 * t14 + t15 * t2;
    t1 = t23 * (0.13837353901667760697e-2 * t21 * t19 * t6 + 0.38437094171299335269e-4 * t6 * t1 * t18 * t12 + 0.30749675337039468217e-3 * t6 * t26 * t7 * t20) + 0.35406967508502449382e1 * t26 * t7 * t20 + 0.44258709385628061726e0 * t1 * t18 * t12 + 0.15933135378826102222e2 * t21 * t19;
    t2 = pow(R, -2);
    t2 = pow(t2, 2);

    return Eigen::Vector3d{
        (t24 * t3 + t12 * (0.44258709385628061728e0 * t5 * t7 - 0.22129354692814030863e0 * t10 * t11) + t20 * (0.53110451262753674073e1 * t13 * t19 - 0.88517418771256123457e0 * t17 * t18) + (t22 * t3 * t6 + (-0.19218547085649667634e-4 * t6 * t10 * t11 + 0.3843709417129933527e-4 * t6 * t5 * t7) * t12 + (-0.7687418834259867054e-4 * t6 * t17 * t18 + 0.46124513005559202323e-3 * t13 * t19 * t6) * t20) * t23) * t2,
        (t24 * t4 + t12 * (0.44258709385628061728e0 * t25 * t7 + 0.22129354692814030863e0 * t8 * t11) + t20 * (0.53110451262753674073e1 * t16 * t19 + 0.88517418771256123457e0 * t9 * t18) + t23 * (t22 * t4 * t6 + t12 * (0.19218547085649667634e-4 * t6 * t8 * t11 + 0.3843709417129933527e-4 * t6 * t25 * t7) + t20 * (0.7687418834259867054e-4 * t6 * t9 * t18 + 0.46124513005559202323e-3 * t16 * t19 * t6))) * t2,
        t1 * t2
    };
}

Eigen::Vector3d AI_IDS_h2_ar_meyer::dipole_vector(std::vector<double> const& q) {
    
    assert(q.size() == 5 && "ERROR: length of coordinate vector != 5");
    assert(IDS_INITIALIZED && "ERROR: IDS is not initialized");

    double R = q[0];
    double Phi = q[1];
    double Theta = q[2];
    double phi1 = q[3];
    double theta1 = q[4];

    double cosTheta = std::cos(Theta);
    gsl_sf_legendre_array_e(norm, lmax_bond, cosTheta, csphase, &LegP[0]);
    
    double cos_theta1 = std::cos(theta1);
    gsl_sf_legendre_array_e(norm, lmax_h2, cos_theta1, csphase, &LegP1[0]);

    double t51, t33, t23, t12, t95, t65, t69, t49, t70, t61, t74, t94, t90, t34, t39, t18, t25, t29, t37, t4, t22, t59, t53, t89, t60, t86, t64, t82, t56, t44, t81, t5, t54, t52, t48, t30, t62, t80, t32, t8, t45, t40, t55, t84, t47, t92, t57, t7, t20, t10, t19, t41, t13, t43, t73, t31, t77, t15, t42, t85, t91, t76, t87, t93, t1, t46, t6, t68, t2, t14, t17, t27, t66, t21, t50, t28, t58, t63, t83, t35, t79, t75, t78, t72, t16, t36, t38, t67, t88, t9, t11, t24, t3, t71, t26;

    t1 = LegP1[index(4, 2)];
    t2 = 2 * phi1;
    t3 = cos(t2);
    t4 = LegP[index(5, 1)];
    t5 = LegP1[index(4, 0)];
    t6 = R * R;
    t7 = pow(t6, 2);
    t8 = R * t6;
    t9 = t8 * t7;
    t10 = t6 * t7;
    t11 = 0.1730716614584837225e-5 * t1 * t3;
    t12 = -0.51921498437545116748e-4 * t5;
    t13 = t4 * t9;
    t14 = cos(Phi);
    t15 = LegP1[index(4, 1)];
    t16 = LegP[index(5, 2)];
    t17 = 2 * Phi;
    t18 = cos(t17);
    t19 = LegP[index(5, 0)];
    t20 = 0.25960749218772558376e-5 * t16;
    t21 = t20 * t18;
    t22 = 0.51921498437545116747e-4 * t19;
    t23 = t15 * t9;
    t24 = cos(phi1);
    t25 = LegP[index(5, 3)];
    t26 = 3 * Phi;
    t27 = cos(t26);
    t26 = sin(t26);
    t28 = sin(Phi);
    t29 = 0.14422638454873643542e-6 * t25;
    t30 = t29 * t26;
    t31 = 0.1730716614584837225e-5 * t4;
    t2 = sin(t2);
    t32 = 3 * phi1;
    t33 = sin(t32);
    t17 = sin(t17);
    t32 = cos(t32);
    t34 = t17 * t33 + t18 * t32;
    t35 = 4 * Phi;
    t36 = cos(t35);
    t35 = sin(t35);
    t37 = t32 * t36 + t33 * t35;
    t38 = LegP[index(5, 4)];
    t39 = LegP1[index(4, 3)];
    t40 = 4 * phi1;
    t41 = cos(t40);
    t40 = sin(t40);
    t42 = t26 * t40 + t27 * t41;
    t43 = 5 * Phi;
    t44 = cos(t43);
    t43 = sin(t43);
    t45 = t40 * t43 + t41 * t44;
    t46 = LegP[index(5, 5)];
    t47 = LegP1[index(4, 4)];
    t48 = sin(phi1);
    t20 = t20 * t15 * t17;
    t49 = exp((-0.57e-1 * R - 0.892e0) * R + 0.7404e1);
    t50 = LegP1[index(2, 2)];
    t51 = LegP[index(3, 1)];
    t52 = LegP1[index(2, 0)];
    t53 = 0.3843709417129933527e-4 * t50 * t3;
    t54 = -0.46124513005559202325e-3 * t52;
    t55 = t51 * t9;
    t56 = LegP[index(3, 3)];
    t57 = 0.3843709417129933527e-4 * t51;
    t58 = 0.19218547085649667634e-4 * t56;
    t59 = t58 * t26;
    t60 = LegP[index(3, 2)];
    t61 = LegP[index(3, 0)];
    t62 = 0.7687418834259867054e-4 * t60;
    t63 = t62 * t18;
    t64 = 0.46124513005559202323e-3 * t61;
    t65 = LegP1[index(2, 1)];
    t62 = t62 * t65;
    t66 = exp((-0.41e-1 * R - 0.930e0) * R + 0.7056e1);
    t67 = LegP[index(1, 1)];
    t68 = 0.53054221792426660758e-3 * t50;
    t69 = t68 * t3;
    t70 = 0.1061084435848533215e-2 * t52;
    t71 = t67 * t9;
    t72 = exp((0.32e-1 * R - 0.1959e1) * R + 0.10602e2);
    t73 = exp((-0.94e-1 * R - 0.760e0) * R + 0.7944e1);
    t74 = 0.44258709385628061728e0 * t50 * t3;
    t75 = -0.53110451262753674074e1 * t52;
    t76 = 0.1509494956010858031e0 * t1 * t3;
    t77 = -0.4528484868032574093e1 * t5;
    t78 = 0.27884599999999999998e3 * t67;
    t79 = 0.44258709385628061728e0 * t51;
    t56 = 0.22129354692814030863e0 * t56;
    t80 = t56 * t26;
    t81 = 0.88517418771256123457e0 * t60;
    t82 = t81 * t18;
    t83 = 0.53110451262753674073e1 * t61;
    t84 = 0.22642424340162870466e0 * t16;
    t85 = t84 * t18;
    t86 = 0.45284848680325740929e1 * t19;
    t87 = t15 * R;
    t88 = t65 * t8 * (-t82 + t83) + t87 * (t86 - t85);
    t89 = 0.12579124633423816925e-1 * t25;
    t90 = t89 * t26;
    t91 = 0.1509494956010858031e0 * t4;
    t92 = 0.53910534143244929675e-2 * R * t34 * t16 - 0.89850890238741549463e-3 * R * t37 * t38;
    t93 = 0.22462722559685387366e-3 * R * t42 * t25 - 0.11231361279842693683e-3 * R * t45 * t46;
    t94 = R * (t91 * t28 - t90) * t1 * t2;
    t81 = -t81 * t6 * t65 - t84 * t15;
    t84 = -0.33443999999999999998e-2 * t67;
    t95 = -t89 * t1 * t3 * t27 + t84 * t14 * t73 * t10 + t81 * t48 * t17;
    t34 = R * t95 + t14 * (R * (t4 * (t76 + t77) + (t75 + t74) * t51 * t6) + t78) + t24 * t88 + t39 * t92 + t47 * t93 + (-t9 * (t1 * t27 * t29 * t3 + t20 * t48) + t13 * (t11 + t12) * t14 + t23 * (-t21 + t22) * t24 + (0.61811307663744186602e-7 * t9 * t34 * t16 - 0.10301884610624031101e-7 * t9 * t37 * t38) * t39 + (-0.12877355763280038877e-8 * t9 * t45 * t46 + 0.25754711526560077752e-8 * t9 * t42 * t25) * t47 + t9 * (t28 * t31 - t30) * t1 * t2) * t49 + (t2 * t8 * (t28 * t79 - t80) - t56 * t3 * t27 * t8) * t50 + (-t62 * t48 * t17 * t9 + t14 * t55 * (t54 + t53) + t50 * (t2 * t9 * (t28 * t57 - t59) - t58 * t3 * t27 * t9) + t9 * (-t63 + t64) * t65 * t24) * t66 + (t14 * t71 * (-t69 + t70) - t9 * (t68 * t28 * t2 * t67 + 0.10610844358485332152e-2 * cosTheta * t24 * t65)) * t72 + t94;
    t37 = -t17 * t32 + t18 * t33;
    t42 = -t32 * t35 + t33 * t36;
    t45 = -t26 * t41 + t27 * t40;
    t43 = t40 * t44 - t41 * t43;
    t44 = t2 * t8 * (t79 * t14 + t56 * t27) - t80 * t3 * t8;
    t56 = 0.53910534143244929675e-2 * R * t37 * t16 + 0.89850890238741549463e-3 * R * t42 * t38;
    t79 = 0.22462722559685387366e-3 * R * t45 * t25 + 0.11231361279842693683e-3 * R * t43 * t46;
    t80 = R * (t91 * t14 + t89 * t27) * t1 * t2;
    t10 = t84 * t28 * t73 * t10 - t90 * t1 * t3 + t81 * t17 * t24;
    t10 = R * t10 + t28 * (R * (t4 * (-t76 + t77) + (t75 - t74) * t51 * t6) + t78) + t39 * t56 + t47 * t79 + t48 * (t65 * t8 * (t82 + t83) + t87 * (t86 + t85)) + t49 * (-t9 * (t30 * t1 * t3 + t20 * t24) + t28 * t13 * (-t11 + t12) + t39 * (0.61811307663744186602e-7 * t9 * t37 * t16 + 0.10301884610624031101e-7 * t9 * t42 * t38) + t47 * (0.25754711526560077752e-8 * t9 * t45 * t25 + 0.12877355763280038877e-8 * t9 * t43 * t46) + t48 * t23 * (t21 + t22) + t9 * (t31 * t14 + t29 * t27) * t1 * t2) + t50 * t44 + t66 * (-t62 * t24 * t17 * t9 + t28 * t55 * (t54 - t53) + t50 * (t2 * t9 * (t57 * t14 + t58 * t27) - t59 * t3 * t9) + t9 * (t63 + t64) * t65 * t48) + t72 * (t28 * t71 * (t69 + t70) - t9 * (t68 * t14 * t2 * t67 + 0.10610844358485332152e-2 * cosTheta * t48 * t65)) + t80;
    t2 = t17 * t2 + t18 * t3;
    t3 = t9 * t2;
    t11 = t26 * t33 + t27 * t32;
    t12 = t35 * t40 + t36 * t41;
    t14 = t14 * t24 + t28 * t48;
    t17 = 0.35406967508502449382e1 * t51 * t8 * t14 * t65;
    t1 = 0.18113939472130296371e1 * t87 * t4 * t14 + R * (t6 * (0.15933135378826102222e2 * t52 * t61 + 0.33443999999999999999e-2 * t7 * cosTheta * t73) + 0.22642424340162870464e2 * t5 * t19) - 0.278846e3 * cosTheta + t49 * (0.20768599375018046699e-4 * t13 * t15 * t14 + 0.86535830729241861246e-6 * t3 * t16 * t1 + 0.41207538442496124403e-7 * t9 * t11 * t25 * t39 + 0.25754711526560077749e-8 * t9 * t12 * t38 * t47 + 0.25960749218772558374e-3 * t5 * t19 * t9) + t66 * (0.30749675337039468217e-3 * t55 * t14 * t65 + 0.13837353901667760697e-2 * t52 * t61 * t9 + 0.38437094171299335269e-4 * t3 * t60 * t50) + t72 * (0.21221688716970664302e-2 * t52 * cosTheta * t9 + 0.10610844358485332152e-2 * t71 * t14 * t65) + 0.44258709385628061726e0 * t8 * t2 * t60 * t50 + 0.75474747800542901549e-1 * R * t2 * t16 * t1 + 0.35940356095496619785e-2 * R * t11 * t25 * t39 + 0.22462722559685387364e-3 * R * t12 * t38 * t47 + t17;
    t2 = 0.1e1 / R;
    t3 = pow(t2, 2.0);
    t2 = t2 * t3;
    t2 = t2 * pow(t3, 2.0);
    
    return Eigen::Vector3d{
        t34 * t2,
        t10 * t2,
        t1 * t2
    };
}

