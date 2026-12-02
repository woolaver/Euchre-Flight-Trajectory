%CFD Validation

clear
clc
close all

alpha_CFD = deg2rad(linspace(-20, 20, 17));
alpha_blend = deg2rad(linspace(-30, 30, 200));
Mach_vec = linspace(1.5, 9, 200);

CL_vec_CFD = readmatrix("csv_files\Half_Cone_CFD_CL.csv");
CD_vec_CFD = readmatrix("csv_files\Half_Cone_CFD_CD.csv");

CL_vec_blend = readmatrix("csv_files\Half_Cone_blended_CL.csv");
CD_vec_blend = readmatrix("csv_files\Half_Cone_blended_CD.csv");

vehicleProperties = half_cone_properties();

length = vehicleProperties.length;
height = vehicleProperties.height;

alt = 1;
M_inf = 4;
[~, a, ~, rho] = atmoscoesa(alt);
V_inf = M_inf*a;

Sref = .52;
Tw = 288;

for i = 1:200
    CL = interp2(alpha_blend, Mach_vec, CL_vec_blend, alpha_blend(i), M_inf, 'linear');
    CD = interp2(alpha_blend, Mach_vec, CD_vec_blend, alpha_blend(i), M_inf, 'linear');
    L_body = .5*rho*V_inf^2*Sref*CL;
    D_body = .5*rho*V_inf^2*Sref*CD;
    [Fx, Fy, Q_conv_rate] = refTempMethod(length, height, alt, M_inf, alpha_blend(i), Tw);
    if(isnan(Fx))
        Fx = 0;
    end
    if(isnan(Fy))
        Fy = 0;
    end
    L_total = L_body + Fy;
    D_total = D_body + Fx;
    CL_blend(i) = L_total/(.5*rho*V_inf^2*Sref);
    CD_blend(i) = D_total/(.5*rho*V_inf^2*Sref);
end

L_D_CFD = CL_vec_CFD ./ CD_vec_CFD;
L_D_blend = CL_blend ./ CD_blend;

figure()
hold on
plot(rad2deg(alpha_blend), L_D_blend, 'LineWidth', 1)
plot(rad2deg(alpha_CFD), L_D_CFD(3, :), 'LineWidth', 1)
xlabel('\alpha (deg)')
ylabel('L/D')
title("L/D vs. Alpha at Mach 4")
legend('Blended model', 'CFD')
hold off

