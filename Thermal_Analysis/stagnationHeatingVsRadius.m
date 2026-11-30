%compare stagnation heating vs. nose cone radius at launch

clear
clc
close all

vehicleProperties = half_cone_properties();

M_inf = 8;
noseRadius = linspace(0.005, 0.1, 100); % m
alt = 1; %m
stagnationHeating = zeros(size(noseRadius));
CD0 = zeros(size(noseRadius));
T_nose = 288;
gamma = 1.4;
R_b = .4;
vehicle_length = vehicleProperties.length;
theta_c = atan(R_b/vehicle_length);


CpMax = (2/(gamma*M_inf^2)) * (((((gamma+1)^2*M_inf^2)/(4*gamma*M_inf^2-2*(gamma-1)))^(gamma/(gamma-1))) * ((1-gamma+2*gamma*M_inf^2)/(gamma+1)) - 1);

for i = 1:100
    vehicleProperties.R_nose = noseRadius(i);
    stagnationHeating(i) = fayRiddellMethod(vehicleProperties, M_inf, alt, T_nose);
    CD0(i) = (CpMax/2)*(1 - sin(theta_c)^4)*(noseRadius(i)/R_b)^2;
end

figure()
plot(noseRadius, stagnationHeating, 'LineWidth', 1, 'Color', 'Blue')
xlabel('Nose Radius (m)')
ylabel('Stagnation Point Heating (W)')
title('Stagnation Point Heating vs. Nose Cone Radius')

figure()
plot(noseRadius, CD0, 'LineWidth', 1, 'Color', 'Blue')
xlabel('Nose Radius (m)')
ylabel('Pressure Drag Coefficient')
title('Nose Cone Pressure Drag Coefficient Estimate vs. Nose Cone Radius')