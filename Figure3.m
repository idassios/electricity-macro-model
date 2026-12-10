% Figure 3: Influence of the macroeconomic period

delta_fixed = 0.1;
gammaC_fixed = 1;
gammaI = 0.1;
gammaG = 0;

T_values = linspace(1,200,1000);
rhoT = zeros(size(T_values));

B = [zeros(m,1); beta*delta_fixed; 0; 0];

v0 = gammaG-gammaI-1.2*gammaC_fixed;
v = [0.1*gammaC_fixed; 0.1*gammaC_fixed];

for j = 1:length(T_values)

    T = T_values(j);

    Phi = expm(A*T);
    Gamma = A\((Phi-eye(N))*B);
    H = L*(A\(Phi-eye(N)))/T;
    J = L*(A\(Gamma-T*B))/T;

    M = [Phi, Gamma*e', zeros(N,2);
         v0*e*H, U+v0*J*e*e', e*v';
         f*H, J*f*e', R];

    rhoT(j) = max(abs(eig(M)));

end

% Plot
figure('Color','w','Position',[100 100 850 600]);

plot(T_values,rhoT, ...
    'Color',[0.13 0.22 0.30],'LineWidth',2.2);

hold on;

yline(1,'--','Color',[0.55 0.25 0.20], ...
    'LineWidth',1.5);

xlabel('$T$','Interpreter','latex','FontSize',18);
ylabel('$\rho(\mathcal{M})$', ...
    'Interpreter','latex','FontSize',18);

legend({'Spectral radius','Stability threshold'}, ...
    'Location','best','FontSize',12);

set(gca,'FontName','Times New Roman', ...
    'FontSize',14,'LineWidth',1, ...
    'TickDir','out','Layer','top');

xlim([1 200]);
box on;

exportgraphics(gcf,'Figure 3.jpg','Resolution',600);
