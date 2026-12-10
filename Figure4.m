% Figure 4: Government expenditure and macroeconomic period

delta_fixed = 0.1;
gammaC_fixed = 1;
gammaI = 0.1;

gammaG_values = linspace(0,15,300);
T_values = linspace(1,200,300);

rhoGT = zeros(length(T_values),length(gammaG_values));

B = [zeros(m,1); beta*delta_fixed; 0; 0];

v = [0.1*gammaC_fixed; 0.1*gammaC_fixed];

for i = 1:length(T_values)

    T = T_values(i);

    Phi = expm(A*T);
    Gamma = A\((Phi-eye(N))*B);
    H = L*(A\(Phi-eye(N)))/T;
    J = L*(A\(Gamma-T*B))/T;

    for j = 1:length(gammaG_values)

        gg = gammaG_values(j);
        v0 = gg-gammaI-1.2*gammaC_fixed;

        M = [Phi, Gamma*e', zeros(N,2);
             v0*e*H, U+v0*J*e*e', e*v';
             f*H, J*f*e', R];

        rhoGT(i,j) = max(abs(eig(M)));

    end
end

% Plot
figure('Color','w','Position',[100 100 850 600]);

contourf(gammaG_values,T_values,double(rhoGT<1), ...
    [-0.5 0.5 1.5],'LineColor','none');

hold on;

contour(gammaG_values,T_values,rhoGT,[1 1], ...
    'LineColor',[0.13 0.22 0.30], ...
    'LineWidth',2);

colormap([0.90 0.89 0.87;
          0.40 0.55 0.65]);

clim([0 1]);

xlabel('$\gamma_G$','Interpreter','latex','FontSize',18);
ylabel('$T$','Interpreter','latex','FontSize',18);

cb = colorbar;
cb.Ticks = [0.25 0.75];
cb.TickLabels = {'Unstable','Stable'};
cb.FontName = 'Times New Roman';
cb.FontSize = 13;

set(gca,'FontName','Times New Roman', ...
    'FontSize',14,'LineWidth',1, ...
    'TickDir','out','Layer','top');

box on;

exportgraphics(gcf,'Figure 4.jpg','Resolution',600);
