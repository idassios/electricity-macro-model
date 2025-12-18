%% Coupled electricity–macro model (illustrative simulation)
clear; clc;

% ----- Electricity market parameters (from your tables)
a     = [25; 30; 28];          % EUR/MWh
b     = [0.04; 0.05; 0.06];    % EUR/MWh^2
kappa = [0.10; 0.12; 0.09];    % response rates

k  = 0.5;                      % price sensitivity to imbalance
h  = 0.3;                      % stabilizer gain
lam0 = 50;                     % reference price (EUR/MWh)

% ----- Macro block parameters (your illustrative set)
alpha = 0.4;
gamma = 0.02;
c0 = 10;  c1 = 0.6;
i0 = 5;   i1 = 0.2;

delta = 0.5;                   % electricity intensity in eq (7)

% ----- Demand shares (use your initial demands to fix weights)
D10 = 110; D20 = 100;
Dtot0 = D10 + D20;
w = [D10; D20] / Dtot0;         % w1+w2 = 1

% ----- Initial conditions
S10 = 100; S20 = 120; S30 = 90;
E0  = (S10+S20+S30) - Dtot0;     % consistent with definition of imbalance
lam_init = 50;

% Consistent Y(0) with eq (7): Dtot(0)=delta*Y(0)
Y0 = Dtot0 / delta;             % = 420 with your numbers

x0 = [S10; S20; S30; E0; lam_init; Y0];

% ----- Time horizon (interpret as "months" if you want)
tspan = [0 60];

% Solve
opts = odeset('RelTol',1e-8,'AbsTol',1e-10);
[t,x] = ode45(@rhs, tspan, x0, opts);

S1 = x(:,1); S2 = x(:,2); S3 = x(:,3);
E  = x(:,4);
lam = x(:,5);
Y  = x(:,6);

Supply = S1+S2+S3;
DemandTot = delta * Y;

% ----- Plots
figure; plot(t, lam, t, lam0*ones(size(t)));
xlabel('t'); ylabel('\lambda (EUR/MWh)'); legend('\lambda(t)','\lambda_0'); grid on;

figure; plot(t, Y);
xlabel('t'); ylabel('Y(t)'); grid on;

figure; plot(t, Supply, t, DemandTot);
xlabel('t'); ylabel('MWh'); legend('Total supply','Total demand = \delta Y'); grid on;

figure; plot(t, E);
xlabel('t'); ylabel('E(t)'); grid on;

% -------- RHS function
function dx = rhs(~, x)
    % unpack parameters from base workspace
    a     = evalin('base','a');
    b     = evalin('base','b');
    kappa = evalin('base','kappa');
    k     = evalin('base','k');
    h     = evalin('base','h');
    lam0  = evalin('base','lam0');

    alpha = evalin('base','alpha');
    gamma = evalin('base','gamma');
    c0    = evalin('base','c0');  c1 = evalin('base','c1');
    i0    = evalin('base','i0');  i1 = evalin('base','i1');

    delta = evalin('base','delta');
    w     = evalin('base','w');

    S = x(1:3);
    E = x(4);
    lam = x(5);
    Y = x(6);

    % Demand enforced by coupling eq (7)
    Dtot = delta * Y;
    D = w * Dtot;

    % (1) Supply dynamics
    dS = kappa .* (lam - (a + b .* S));

    % (3) Imbalance dynamics (using total demand)
    dE = sum(S) - sum(D);

    % (4) Price adjustment
    dlam = -k * E + h*(lam0 - lam);

    % (5)-(6) Macro block
    C = c0 + c1*Y;
    I = i0 + i1*Y;
    dY = alpha*(C + I - Y) - gamma*lam;

    dx = [dS; dE; dlam; dY];
end