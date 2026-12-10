% Figure 2: Influence of government expenditure

delta_fixed = 0.1;
gammaC_fixed = 1;
gammaI = 0.1;
T = 20;

gammaG_values = linspace(0,15,1000);
rhoG = zeros(size(gammaG_values));

B = [zeros(m,1); beta*delta_fixed; 0; 0];

Phi = expm(A*T);
Gamma = A\((Phi-eye(N))*B);
H = L*(A\(Phi-eye(N)))/T;
J = L*(A\(Gamma-T*B))/T;

for j = 1:length(gammaG_values)

    gg = gammaG_values(j);

    v0 = gg-gammaI-1.2*gammaC_fixed;
    v = [0.1*gammaC_fixed; 0.1*gammaC_fixed];

    M = [Phi, Gamma*e', zeros(N,2);
         v0*e*H, U+v0*J*e*e', e*v';
         f*H, J*f*e', R];

    rhoG(j) = max(abs(eig(M)));

end

% Plot
figure('Color','w','Position',[100 100 850 600]);

plot(gammaG_values,rhoG, ...
    'Color',[0.13 0.22 0.30],'LineWidth',2.2);

hold on;

yline(1,'--','Color',[0.55 0.25 0.20], ...
    'LineWidth',1.5);

xlabel('$\gamma_G$','Interpreter','latex','FontSize',18);
ylabel('$\rho(\mathcal{M})$', ...
    'Interpreter','latex','FontSize',18);

legend({'Spectral radius','Stability threshold'}, ...
    'Location','northwest','FontSize',12);

set(gca,'FontName','Times New Roman', ...
    'FontSize',14,'LineWidth',1, ...
    'TickDir','out','Layer','top');

xlim([0 15]);
box on;

exportgraphics(gcf,'Figure 2.jpg','Resolution',600);
