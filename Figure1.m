% Figure 1
figure('Color','w','Position',[100 100 850 600]);

contourf(gammaC,delta,double(rho<1), ...
    [-0.5 0.5 1.5],'LineColor','none');

hold on;

contour(gammaC,delta,rho,[1 1], ...
    'LineColor',[0.13 0.22 0.30], ...
    'LineWidth',2);

colormap([0.90 0.89 0.87;
          0.40 0.55 0.65]);

clim([0 1]);

xlabel('$\gamma_C$','Interpreter','latex','FontSize',18);
ylabel('$\delta$','Interpreter','latex','FontSize',18);

cb = colorbar;
cb.Ticks = [0.25 0.75];
cb.TickLabels = {'Unstable','Stable'};
cb.FontName = 'Times New Roman';
cb.FontSize = 13;

set(gca,'FontName','Times New Roman', ...
    'FontSize',14,'LineWidth',1, ...
    'TickDir','out','Layer','top');

box on;

exportgraphics(gcf,'Figure 1.jpg','Resolution',600);
