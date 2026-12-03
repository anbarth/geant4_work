parabolic_1 = readmatrix("Sr90Film_nonuniform\results\12.02.2026\parabolic_1\radial_profile.csv");
parabolic_075 = readmatrix("Sr90Film_nonuniform\results\12.02.2026\parabolic_075\radial_profile.csv");
parabolic_05 = readmatrix("Sr90Film_nonuniform\results\12.02.2026\parabolic_05\radial_profile.csv");
parabolic_0 = readmatrix("Sr90Film_nonuniform\results\12.02.2026\parabolic_0\radial_profile.csv");

load("../../well_plate_dosimetry/rate_SW.mat");

convfac = 100/(60*60); % Gy/hr -> cGy/s

cmap = viridis(4);

figure; hold on; prettyplot;
xlabel('r (mm)')
ylabel('Dose rate (cGy/s)')
errorbar(r_SW,rate_SW,rate_SW_err,'k','LineWidth',1.5)
errorbar(parabolic_1(:,1),parabolic_1(:,2)*convfac,parabolic_1(:,3)*convfac,'Color',cmap(1,:));
errorbar(parabolic_075(:,1),parabolic_075(:,2)*convfac,parabolic_075(:,3)*convfac,'Color',cmap(2,:));
errorbar(parabolic_05(:,1),parabolic_05(:,2)*convfac,parabolic_05(:,3)*convfac,'Color',cmap(3,:));
errorbar(parabolic_0(:,1),parabolic_0(:,2)*convfac,parabolic_0(:,3)*convfac,'Color',cmap(4,:));


legend('Film dosimetry','Uniform activity', 'Parabolic (0.75)', 'Parabolic (0.5)', 'Parabolic (0)')

xlim([0 7])

%% plot the profiles
R=4.1; % disc radius
parabola = @(ratio, r) (1-(1-ratio)*(r/R).^2) / (0.25*R^2*(ratio+1));
r_pts = linspace(0,R);

figure; hold on; prettyplot;
xlabel('r (mm)');
ylabel('Activity PDF (AU)')
l = 1.5;
plot(r_pts,parabola(1,r_pts),'Color',cmap(1,:),'LineWidth',l)
plot(r_pts,parabola(0.75,r_pts),'Color',cmap(2,:),'LineWidth',l)
plot(r_pts,parabola(0.5,r_pts),'Color',cmap(3,:),'LineWidth',l)
plot(r_pts,parabola(0,r_pts),'Color',cmap(4,:),'LineWidth',l)