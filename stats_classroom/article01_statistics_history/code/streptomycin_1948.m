% 后来随文章补配的教学复算：MRC 1948 链霉素试验六个月死亡率。
data_file = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'data', ...
    'mrc_streptomycin_1948.csv');
T = readtable(data_file, 'TextType', 'string');

T.risk = T.deaths ./ T.patients;
s = T(T.group == "streptomycin", :);
c = T(T.group == "bed_rest_control", :);
risk_difference = c.risk - s.risk;
relative_risk = s.risk / c.risk;

fprintf('streptomycin: %d/%d = %.6f (%.1f%%)\n', s.deaths, s.patients, s.risk, 100*s.risk);
fprintf('bed-rest control: %d/%d = %.6f (%.1f%%)\n', c.deaths, c.patients, c.risk, 100*c.risk);
fprintf('risk difference (control - streptomycin) = %.6f (%.1f%%)\n', risk_difference, 100*risk_difference);
fprintf('relative risk (streptomycin/control) = %.6f\n', relative_risk);
