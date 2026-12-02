%Creates drag polars with fin contributions from CFD results

clear
clc
close all

alpha_vec = deg2rad(linspace(-20, 20, 17));
Mach_vec = linspace(2, 8, 7);

CL_total = zeros([17, 7]);
CD_total = zeros([17, 7]);

CL_vec_CFD = readmatrix("csv_files\Half_Cone_CFD_CL.csv");
CD_vec_CFD = readmatrix("csv_files\Half_Cone_CFD_CD.csv");

alt = 1; %assuming at sea level
vehicleProperties = half_cone_properties();
Sref = vehicleProperties.Sref;

[~, a, ~, rho] = atmoscoesa(alt);

for i = 1:17
    for j = 1:7
        V_inf = a*Mach_vec(j);
        CL = interp2(alpha_vec, Mach_vec, CL_vec_CFD, alpha_vec(i), Mach_vec(j), 'linear');
        CD = interp2(alpha_vec, Mach_vec, CD_vec_CFD, alpha_vec(i), Mach_vec(j), 'linear');
        L_body = .5*rho*V_inf^2*Sref*CL;
        D_body = .5*rho*V_inf^2*Sref*CD;
        [finDrag, finLift, finAlpha] = calcTrimDrag(vehicleProperties, alpha_vec(i), L_body, D_body, alt, Mach_vec(j));
        L_total = L_body + finLift;
        D_total = D_body + finDrag;

        CL_total(i, j) = L_total/(.5*rho*V_inf^2*Sref);
        CD_total(i, j) = D_total/(.5*rho*V_inf^2*Sref);
    end
end

L_D_total = CL_total./CD_total;

figure()
plot(CD_total, CL_total, 'LineWidth', 1)
xlabel("Total CD")
ylabel("Total CL")
title("Drag Polar with Body and Fin Contributions")
legend("Mach 2", 'Mach 3', 'Mach 4', 'Mach 5', 'Mach 6', 'Mach 7', 'Mach 8')

figure()
plot(rad2deg(alpha_vec), L_D_total, 'LineWidth', 1)
xlabel('Angle of Attack (deg)')
ylabel('L/D')
title('L/D vs. Angle of Attack with Trim Drag Contributions')
legend("Mach 2", 'Mach 3', 'Mach 4', 'Mach 5', 'Mach 6', 'Mach 7', 'Mach 8')

[max_LD, max_LD_alpha] = max(L_D_total);
[max_max_LD, max_LD_Mach] = max(max_LD);

disp("Maximum L/D: " + max_max_LD)
disp("Alpha at Max L/D: " + rad2deg(alpha_vec(max_LD_alpha(5))) + " deg")
disp("Mach at Max L/D: " + Mach_vec(max_LD_Mach))
