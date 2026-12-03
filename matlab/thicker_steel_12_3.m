steel_50um = readmatrix("Sr90Film_spectrum\results\11.11.2026\steel_filter_50um\radial_profile.csv");
steel_100um = readmatrix("Sr90Film_spectrum\results\11.11.2026\steel_filter_100um\radial_profile.csv");
steel_1mm = readmatrix("Sr90Film_spectrum\results\12.1.2026\thicker_steel_both_sides\radial_profile.csv");
steel_1mm_50um = readmatrix("Sr90Film_spectrum\results\12.1.2026\thicker_steel_backing\radial_profile.csv");

load("../../well_plate_dosimetry/rate_SW.mat");

convfac = 100/(60*60); % Gy/hr -> cGy/s

figure; hold on; prettyplot;
xlabel('r (mm)')
ylabel('Dose rate (cGy/s)')
errorbar(r_SW,rate_SW,rate_SW_err,'k','LineWidth',1.5)
errorbar(steel_50um(:,1),steel_50um(:,2)*convfac,steel_50um(:,3)*convfac);
errorbar(steel_100um(:,1),steel_100um(:,2)*convfac,steel_100um(:,3)*convfac);
%errorbar(steel_1mm(:,1),steel_1mm(:,2)*convfac,steel_1mm(:,3)*convfac);
errorbar(steel_1mm_50um(:,1),steel_1mm_50um(:,2)*convfac,steel_1mm_50um(:,3)*convfac);

xlim([0 7])

