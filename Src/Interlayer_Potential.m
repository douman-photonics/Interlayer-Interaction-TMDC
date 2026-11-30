
%% Interlayer Interaction Potential in TMD Heterostructures
%
% Reference:
% M. Van der Donck and F. M. Peeters,
% "Interlayer excitons in transition metal dichalcogenide heterostructures,"
% Physical Review B, 98, 115104 (2018).
%
% This program calculates the interlayer electron-hole interaction
% potential using the dielectric function given in the Appendix A of reference paper.
%
% Four potential curves are calculated:
% 1. chi_b = 8 nm, chi_t = 8 nm
% 2. chi_b = 8 nm, chi_t = 0 nm
% 3. chi_b = 2 nm, chi_t = 2 nm (single-sheet approximation)
% 4. Intralayer Rytova-Keldysh potential with r_eff = sqrt(r^2+h^2)
%
% Units:
% Distance     : nm
% Energy       : eV
% Polarizability: nm

clear;
clc;
close all;

%% 1. Physical Constants

C = 1.43996448;       % e^2/(4*pi*epsilon_0) [eV.nm]

%% 2. Dielectric Parameters

eps_b = 1.0;          % Bottom dielectric constant
eps_t = 1.0;          % Top dielectric constant
eps_r = 1.0;          % In-plane dielectric constant
eps_z = 1.0;          % Out-of-plane dielectric constant

h = 1.0;              % Interlayer distance [nm]

%% 3. Radial Grid

r = linspace(0,10,250).';

%% 4. Numerical Integration Parameters

q_max = 35;           % Maximum wave vector [nm^-1]

%% 5. Interlayer Interaction Potentials

% Blue curve:
% chi_b = 8 nm, chi_t = 8 nm

V_blue = calculateInterlayer(r,h, ...
    eps_b,eps_t,eps_r,eps_z,8,8,C,q_max);

% Red curve:
% chi_b = 8 nm, chi_t = 0 nm

V_red = calculateInterlayer(r,h, ...
    eps_b,eps_t,eps_r,eps_z,8,0,C,q_max);

% Green curve:
% chi_b = 2 nm, chi_t = 2 nm
% Single-sheet approximation, not the full X-M-X trilayer model.

V_green = calculateInterlayer(r,h, ...
    eps_b,eps_t,eps_r,eps_z,2,2,C,q_max);

%% 6. Intralayer Rytova-Keldysh Potential
% Equation (8) of the reference paper.
% Effective distance: r_eff = sqrt(r^2+h^2)

chi = 8.0;            % 2D polarizability [nm]
kappa = 1.0;          % Environmental dielectric constant

r0 = chi/(2*kappa);   % Screening length [nm]

r_eff = sqrt(r.^2+h^2);

V_black = zeros(size(r));

for j = 1:length(r)

    x = r_eff(j)/r0;

    % Struve-Bessel difference:
    % H_0(x)-Y_0(x) = (2/pi)*integral(exp(-x*sinh(u)),du)

    HY = (2/pi)*integral( ...
        @(u) exp(-x.*sinh(u)), ...
        0,10, ...
        'RelTol',1e-9, ...
        'AbsTol',1e-11);

    V_black(j) = -C*pi/(2*kappa*r0)*HY;

end

%% 7. Plot Interaction Potentials

figure('Color','w','Position',[100 100 760 520]);

plot(r,V_blue,'b-','LineWidth',2);
hold on;

plot(r,V_red,'r--','LineWidth',2);

plot(r,V_green,'g-.','LineWidth',2);

plot(r,V_black,'k:','LineWidth',2.2);

xlabel('Electron-Hole Separation, r (nm)');
ylabel('Interaction Potential (eV)');

title('Interlayer Interaction Potential in TMD Heterostructures');

legend( ...
    '\chi_{2D}^{b} = 8 nm, \chi_{2D}^{t} = 8 nm', ...
    '\chi_{2D}^{b} = 8 nm, \chi_{2D}^{t} = 0 nm', ...
    '\chi_{2D}^{b} = 2 nm, \chi_{2D}^{t} = 2 nm (approx.)', ...
    'Intralayer Rytova-Keldysh potential', ...
    'Location','best');

xlim([0 10]);

grid on;
box on;

set(gca,'FontSize',11,'LineWidth',1);

%% 8. Save Results

if ~exist('Results','dir')
    mkdir('Results');
end

exportgraphics(gcf, ...
    'Results/Interlayer_Potential_Fig2a.png', ...
    'Resolution',300);

savefig(gcf, ...
    'Results/Interlayer_Potential_Fig2a.fig');

%% 9. Display Numerical Results

fprintf('\nINTERLAYER INTERACTION POTENTIAL\n');
fprintf('----------------------------------------\n');

fprintf('Interlayer distance : %.2f nm\n',h);
fprintf('Bottom dielectric   : %.2f\n',eps_b);
fprintf('Top dielectric      : %.2f\n',eps_t);
fprintf('In-plane dielectric : %.2f\n',eps_r);
fprintf('Out-of-plane dielectric: %.2f\n',eps_z);

test_r = [0 1 2 5 10];

fprintf('\nPOTENTIAL VALUES\n');
fprintf('----------------------------------------\n');

for j = 1:length(test_r)

    R = test_r(j);

    fprintf('\nr = %.1f nm\n',R);

    fprintf('Blue  : %.6f eV\n',interp1(r,V_blue,R));
    fprintf('Red   : %.6f eV\n',interp1(r,V_red,R));
    fprintf('Green : %.6f eV\n',interp1(r,V_green,R));
    fprintf('Black : %.6f eV\n',interp1(r,V_black,R));

end

%% 10. Analytical Limit Test
%
% For chi_b = chi_t = 0:
%
% epsilon(q) = exp(h*q)
%
% V(r) = -C/sqrt(r^2+h^2)

V_test = calculateInterlayer(r,h, ...
    eps_b,eps_t,eps_r,eps_z,0,0,C,q_max);

V_analytical = -C./sqrt(r.^2+h^2);

max_error = max(abs(V_test-V_analytical));

fprintf('\nANALYTICAL LIMIT TEST\n');
fprintf('----------------------------------------\n');

fprintf('Maximum absolute error: %.6e eV\n',max_error);

if max_error < 1e-5
    fprintf('Analytical test: PASSED\n');
else
    fprintf('Analytical test: FAILED\n');
end

fprintf('\nSimulation completed.\n');

%% =========================================================
% Function 1: Interlayer Interaction Potential
% =========================================================

function V = calculateInterlayer(r,h, ...
    eps_b,eps_t,eps_r,eps_z,chi_b,chi_t,C,q_max)

    eta = sqrt(eps_r/eps_z);

    V = zeros(size(r));

    for j = 1:length(r)

        R = r(j);

        integrand = @(q) ...
            besselj(0,q.*R) .* ...
            exp(-eta*h.*q) ./ ...
            dielectricScaled(q,eps_b,eps_t, ...
            eps_r,eps_z,chi_b,chi_t);

        integral_value = integral( ...
            integrand,0,q_max, ...
            'RelTol',1e-9, ...
            'AbsTol',1e-11);

        V(j) = -C*integral_value;

    end

end

%% =========================================================
% Function 2: Scaled Dielectric Function
% =========================================================

function eps_scaled = dielectricScaled(q, ...
    eps_b,eps_t,eps_r,eps_z,chi_b,chi_t)

    A = eps_b + eps_t + (chi_b+chi_t).*q;

    B = eps_r*eps_z + ...
        (eps_b+chi_b.*q).*(eps_t+chi_t.*q);

    D = sqrt(eps_r*eps_z);

    % Stable exponential representation

    t = exp(-2*sqrt(eps_r/eps_z).*q);

    eps_scaled = ...
        A.*(1+t)/4 + ...
        B.*(1-t)/(4*D);

end