%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%Static calculation of a tensegrity tower %%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% /* This Source Code Form is subject to the terms of the Mozilla Public
% * License, v. 2.0. If a copy of the MPL was not distributed with this
% * file, You can obtain one at http://mozilla.org/MPL/2.0/.
%
% Steps of static calculation:
% 1.Specify material properties
% 2.Manual nodal position, connectivity specification
% 3.Boundary pinned nodes
% 4.Group of elements
% 5.Prestress design
% 6.Cross sectional area design
% 7.Generate input file of ANSYS (optional)
% 8.Mass matrix and damping matrix and Modal analysis (optional)
% 9.External force, forced motion of nodes, shrink of strings
% 10.Equilibrium calculation
% 11. Plot and make video, output data to TECPLOT(optional)

%%

clc;clear all;close all;

% Specify material properties
[consti_data,Eb,Es,sigmab,sigmas,rho_b,rho_s]=material_lib('Carbon_Rod','Elastic_cord');
material{1}='linear_elastic';
material{2}=1;

% cross section design cofficient
thick=1e-3;
hollow_solid=1;
c_b=0.1;
c_s=0.1;
substep=10;
lumped=0;
saveimg=0;
savedata=0;
savevideo=1;
gravity=1;
run_stamp=datestr(now, 'yyyy-mm-dd_HH-MM-SS');
savePath=fullfile(fileparts(mfilename('fullpath')), 'hip_grf_final_output', run_stamp);
if ~exist(savePath,'dir'), mkdir(savePath); end
fprintf('All outputs for this run will be saved to: %s\n', savePath);


%% N C of the structure

small_l = 0.092*2;
long_l = 0.200*2;
edge_radius = 0.060*2;
delta_length = 0.01*2;

%top snelson nodes
N = top_snelson(edge_radius, long_l);
N = [N joint_bar_nodes(small_l, N, delta_length)];
N = [N bottom_snelson(edge_radius, long_l, N, delta_length)];

%top snelson connections - bars
C_b_in = [1 6; 2 4; 3 5];
C_b_in = [C_b_in; 7 8];
C_b_in = [C_b_in; 9 14; 10 12; 11 13];
C_b = tenseg_ind2C(C_b_in,N);

%snelson connections - strings
%top
C_s_in = [4 5; 5 6; 6 4; 1 4; 2 5; 3 6];
%middel inner
C_s_in = [C_s_in; 4 7; 5 7; 6 7];
C_s_in = [C_s_in; 7 9; 7 10; 7 11];
C_s_in = [C_s_in; 8 9; 8 10; 8 11];
C_s_in = [C_s_in; 8 4; 8 5; 8 6];
%bottom
C_s_in = [C_s_in; 9 10; 10 11; 11 9; 12 13; 13 14; 14 12; 9 12; 10 13; 11 14];
% active cables at the sides
C_s_in = [C_s_in; 4 9; 5 10; 6 11];
C_s_in = [C_s_in; 4 11; 5 9; 6 10];
C_s = tenseg_ind2C(C_s_in,N);

C=[C_b;C_s];
[ne,nn]=size(C);

% Plot the structure
tenseg_plot(N,C_b,C_s);
title('Snelson', 'FontSize', 16);

%% Boundary constraints

% Prestress boundary: only top 3 nodes fixed - used only for null-space computation
pinned_X_pre=[1:3]'; pinned_Y_pre=[1:3]'; pinned_Z_pre=[1:3]';
[Ia_pre,~,~,~]=tenseg_boundary(pinned_X_pre,pinned_Y_pre,pinned_Z_pre,nn);

% Full simulation boundary: top + bottom nodes - used for loading and equilibrium
pinned_X=[1:3, 12:14]'; pinned_Y=[1:3, 12:14]'; pinned_Z=[1:3, 12:14]';
[Ia,Ib,a,b]=tenseg_boundary(pinned_X,pinned_Y,pinned_Z,nn);

%% Group information

gr={(1:3);(4);(5:7);(8:10);(11:13);(14:16);(17:19);(20:22);(23:25);(26:28);(29:31);(32:34);(35:37);(38:40)};
Gp=tenseg_str_gp(gr,C);

%% self-stress design

% Use Ia_pre (top 3 nodes only) so the null space reflects free-floating bottom
[A_1a,A_1ag,A_2a,A_2ag,l,l_gp]=tenseg_equilibrium_matrix1(N,C,Gp,Ia_pre);
[U1,U2,V1,V2,S1]=tenseg_svd(A_1ag);


%% find q_gp: max-min prestress on passive members; active cables (groups 13-14) near-zero

n_modes   = size(V2, 2);
n_gp      = size(V2, 1);   % = 14
n_bar_gp  = 3;
n_act_gp  = 2;
eps_act   = 1e-4;

bar_rows = 1 : n_bar_gp;
str_rows = n_bar_gp+1 : n_gp-n_act_gp;
act_rows = n_gp-n_act_gp+1 : n_gp;

n_bar = numel(bar_rows);
n_str = numel(str_rows);
n_act = numel(act_rows);

f = [zeros(n_modes, 1); -1];

A_str    = [-V2(str_rows, :),  ones(n_str, 1)];
b_str    = zeros(n_str, 1);

A_bar    = [ V2(bar_rows, :),  ones(n_bar, 1)];
b_bar    = zeros(n_bar, 1);

A_act_hi = [ V2(act_rows, :), zeros(n_act, 1)];   b_act_hi = eps_act * ones(n_act, 1);
A_act_lo = [-V2(act_rows, :), zeros(n_act, 1)];   b_act_lo = zeros(n_act, 1);

A_all = [A_str; A_bar; A_act_hi; A_act_lo];
b_all = [b_str; b_bar; b_act_hi; b_act_lo];

lb = [-ones(n_modes, 1); 0];
ub = [ ones(n_modes, 1); Inf];

xopt = linprog(f, A_all, b_all, [], [], lb, ub);

if isempty(xopt)
    error('linprog failed: no feasible prestress found. Try relaxing eps_act.');
end

z     = xopt(1:n_modes);
gamma = xopt(end);
fprintf('Max-min margin gamma:         %.2e\n', gamma);
fprintf('Active cable group tensions:  %.2e  %.2e\n', V2(act_rows(1),:)*z, V2(act_rows(2),:)*z);

z    = z / norm(z);
q_gp = V2 * z;
q    = Gp * q_gp;
t    = diag(l) * q;
t_gp = pinv(Gp) * t;

q_gp


%% material initial conditions

D_o = 0.01;
D_i = D_o - 2*thick;
A_bar = 0.25*pi*(D_o^2 - D_i^2);
A_string = 1e-6;

nb = size(C_b, 1);
index_b = 1:nb;
index_s = nb+1:ne;

A   = [A_bar * ones(nb, 1); A_string * ones(ne-nb, 1)];
E   = [Eb * ones(nb, 1);    Es * ones(ne-nb, 1)];
rho = [rho_b * ones(nb, 1); rho_s * ones(ne-nb, 1)];

%% finding original pre-stress - sweep
scales = logspace(2, 5, 50);
stable = false(1, numel(scales));

ind_dnb=3*(1:3)'; dnb0=-0.03*ones(3,1);
ind_w= [];  w = [];
ind_dl0 = [];  dl0  = [];

%% sweep

% for i = 1:numel(scales)
%     % 1. Recompute prestress for this scale
%     z_i = z / norm(z) * scales(i);
%     q_gp_i = V2 * z_i;
%     q_i    = Gp * q_gp_i;
%     t_i    = diag(l) * q_i;
%     l0_i   = E.*A.*l ./ (t_i + E.*A);
%     mass_i = rho .* A .* l0_i; 

%     % 2. Build load with disturbance
%     [w_t_i, dnb_t_i, l0_t_i, Ia_i, Ib_i] = tenseg_load_prestress( ...
%         substep, ind_w, w, ind_dnb, dnb0, ind_dl0, dl0, ...
%         l0_i, b, gravity, [0;0;-9.8], C, mass_i);

%     % 3. Solve
%     data_i.N=N; data_i.C=C; data_i.ne=ne; data_i.nn=nn;
%     data_i.Ia=Ia_i; data_i.Ib=Ib_i;
%     data_i.E=E; data_i.A=A; data_i.l0=l0_i;
%     data_i.index_b=index_b; data_i.index_s=index_s;
%     data_i.consti_data=consti_data; data_i.material=material;
%     data_i.w_t=w_t_i;
%     data_i.dnb_t=dnb_t_i;
%     data_i.l0_t=l0_t_i;
%     data_i.substep=substep;
%     data_out_i = static_solver2(data_i);

%     stable(i) = data_out_i.Fpn_out(end) < 1e-4;
%     fprintf('scale=%.1e, converged=%d, residual=%.2e\n', ...
%         scales(i), stable(i), data_out_i.Fpn_out(end));
% end

% last_unstable = find(~stable, 1, 'last');

%% value
min_valid_scale = 10000;


%% calculating initial pre-stress values

z = z*min_valid_scale;
q_gp = V2 * z;
q    = Gp * q_gp;
t    = diag(l) * q;
t_gp = pinv(Gp) * t;


%% calculating element mass

l0   = E.*A.*l ./ (t + E.*A);
mass = rho .* A .* l0;

%% mass matrix and damping matrix
M=tenseg_mass_matrix(mass,C,lumped);

d=0;
D=d*2*max(sqrt(mass.*E.*A./l0))*eye(3*nn);

%% loading - uses full boundary (b from all 6 pinned nodes)

ind_dnb=3*(1:3)'; dnb0=-0.03*ones(3,1);
ind_w= [];  w = [];
ind_dl0 = [];  dl0  = [];

[w_t,dnb_t,l0_t,Ia_new,Ib_new]=tenseg_load_prestress(substep,ind_w,w,ind_dnb,dnb0,ind_dl0,dl0,l0,b,gravity,[0;0; -9.8],C,mass);

%% equilibrium calculation

data.N=N; data.C=C; data.ne=ne; data.nn=nn; data.Ia=Ia_new; data.Ib=Ib_new;
data.E=E; data.A=A; data.l0=l0; data.index_b=index_b; data.index_s=index_s;
data.consti_data=consti_data;   data.material=material;
data.w_t=w_t;
data.dnb_t=dnb_t;
data.l0_t=l0_t;
data.substep=substep;

data_out=static_solver2(data);

t_t=data_out.t_out;
n_t=data_out.n_out;
N_out=data_out.N_out;


%% Plot displacement vs forces

z_idx = [3*12, 3*13, 3*14];
GRF_z = zeros(1, substep);

for s = 1:substep
    N_s = reshape(n_t(:,s), 3, nn);
    t_s = t_t(:,s);
    
    F_nodal = zeros(3*nn, 1);
    for e = 1:ne
        h  = find(C(e,:) ==  1);
        ti = find(C(e,:) == -1);
        dN = N_s(:,h) - N_s(:,ti);
        le = norm(dN);
        u  = dN / le;
        
        F_nodal(3*ti-2:3*ti) = F_nodal(3*ti-2:3*ti) + t_s(e)*u;
        F_nodal(3*h-2:3*h)   = F_nodal(3*h-2:3*h)   - t_s(e)*u;
    end
    
    GRF_z(s) = -sum(F_nodal(z_idx));
end


t_final = data_out.t_out(:, end);
fprintf('Min string force: %.4f N\n', min(t_final(index_s)));
fprintf('GRF_z at final substep: %.4f N\n', GRF_z(end));

top_z_idx = 3*(1:3);
disp_z = mean(n_t(top_z_idx, :), 1) - mean(N(3, 1:3));

figure;
plot(-disp_z*1000, GRF_z);
xlabel('Vertical displacement (mm)');
ylabel('Total GRF (N)');
title('Vertical stiffness', 'FontSize', 16);

%% Plot final configuration
tenseg_plot_catenary(reshape(n_t(:,end),3,[]),C_b,C_s,[],[],[0,0],[],[],l0_t(index_s,end));

%% Animate initial-case motion and save video

anim_path = fullfile(savePath, 'initial_case_motion.mp4');
v         = VideoWriter(anim_path, 'MPEG-4');
v.FrameRate = 8;
open(v);

fig_anim = figure('Visible', 'on');
for s = 1:substep
    N_s = reshape(n_t(:, s), 3, nn);
    clf(fig_anim);
    figure(fig_anim);
    tenseg_plot_catenary(N_s, C_b, C_s, [], [], [0 0], [], [], l0_t(index_s, s));
    view(-37.5, 20);
    axis vis3d;
    title(sprintf('Initial case - substep %d / %d  |  GRF_z = %.2f N', ...
                  s, substep, GRF_z(s)), 'FontSize', 16);
    xlabel('X (m)'); ylabel('Y (m)'); zlabel('Z (m)');
    drawnow;
    writeVideo(v, getframe(fig_anim));
end

close(v);
close(fig_anim);
fprintf('Motion video saved: %s\n', anim_path);

%% save output data
if savedata==1
    save(fullfile(savePath,['tower_static_',material{1},'.mat']));
end

%% make video
name=fullfile(savePath,['tower_',material{1},'_slack_',num2str(material{2})]);
tenseg_video_slack(n_t,C_b,C_s,l0_t,index_s,[],[],[],min(substep,50),name,savevideo,material{2});

%% all groups

save_dir = savePath;

scale_factors = linspace(1.0, 1.5, 6);
colors = parula(numel(scale_factors));

sweep_gps = 4:12;  % all passive string groups
K_store          = zeros(numel(sweep_gps), numel(scale_factors));
GRF_at_30mm      = zeros(numel(sweep_gps), numel(scale_factors));
GRF_store_indiv  = zeros(numel(sweep_gps), numel(scale_factors), substep);
disp_store_indiv = zeros(numel(sweep_gps), numel(scale_factors), substep);

for gi = 1:numel(sweep_gps)
    gp_idx = sweep_gps(gi);

    figure; hold on;
    title(sprintf('Ground Reaction Forces - Group %d Prestress Sweep', gp_idx), 'FontSize', 16);

    for si = 1:numel(scale_factors)

        q_gp_i = q_gp;
        q_gp_i(gp_idx) = q_gp(gp_idx) * scale_factors(si);

        q_i    = Gp * q_gp_i;
        t_i    = diag(l) * q_i;
        l0_i   = E.*A.*l ./ (t_i + E.*A);
        mass_i = rho .* A .* l0_i;

        gp_temp   = gr{gp_idx};
        k_gp_temp   = element_axial_stiffness(C(gp_temp,:), N(:), E(gp_temp), A(gp_temp), t_i(gp_temp));
        K_gp   = mean(k_gp_temp);
        K_store(gi, si) = K_gp;

        [w_t_i, dnb_t_i, l0_t_i, Ia_i, Ib_i] = tenseg_load_prestress( ...
            substep, ind_w, w, ind_dnb, dnb0, ind_dl0, dl0, ...
            l0_i, b, gravity, [0;0;-9.8], C, mass_i);

        data_i.N=N; data_i.C=C; data_i.ne=ne; data_i.nn=nn;
        data_i.Ia=Ia_i; data_i.Ib=Ib_i;
        data_i.E=E; data_i.A=A; data_i.l0=l0_i;
        data_i.index_b=index_b; data_i.index_s=index_s;
        data_i.consti_data=consti_data; data_i.material=material;
        data_i.w_t=w_t_i; data_i.dnb_t=dnb_t_i; data_i.l0_t=l0_t_i;
        data_i.substep=substep;
        data_out_i = static_solver2(data_i);

        t_t_i = data_out_i.t_out;
        n_t_i = data_out_i.n_out;

        z_idx   = [3*12, 3*13, 3*14];
        GRF_z_i = zeros(1, substep);
        for s = 1:substep
            N_s = reshape(n_t_i(:,s), 3, nn);
            t_s = t_t_i(:,s);
            F_nodal = zeros(3*nn, 1);
            for e = 1:ne
                h  = find(C(e,:) ==  1);
                ti = find(C(e,:) == -1);
                dN = N_s(:,h) - N_s(:,ti);
                u  = dN / norm(dN);
                F_nodal(3*ti-2:3*ti) = F_nodal(3*ti-2:3*ti) + t_s(e)*u;
                F_nodal(3*h-2:3*h)   = F_nodal(3*h-2:3*h)   - t_s(e)*u;
            end
            GRF_z_i(s) = -sum(F_nodal(z_idx));
        end

        top_z_idx = 3*(1:3);
        disp_z_i  = mean(n_t_i(top_z_idx,:), 1) - mean(N(3, 1:3));
        [~, idx_30] = min(abs(disp_z_i*1000 - (-30)));
        GRF_at_30mm(gi, si)         = GRF_z_i(idx_30);
        GRF_store_indiv(gi, si, :)  = GRF_z_i;
        disp_store_indiv(gi, si, :) = disp_z_i;

        plot(-disp_z_i*1000, GRF_z_i, 'Color', colors(si,:), ...
             'DisplayName', sprintf('%.2fx Pretension', scale_factors(si)));
    end

    xlabel('Vertical displacement (mm)');
    ylabel('Total GRF (N)');
    legend('Location', 'best', 'FontSize', 12);
    ylim([0 600]);
    hold off;

    exportgraphics(gcf, fullfile(save_dir, sprintf('vertical_stiffness_group%02d.png', gp_idx)), 'Resolution', 300);
    close(gcf);
end

figure; hold on;
group_colors = lines(numel(sweep_gps));
for gi = 1:numel(sweep_gps)
    gp_idx = sweep_gps(gi);
    plot(scale_factors, GRF_at_30mm(gi, :), '-o', ...
         'Color', group_colors(gi, :), ...
         'DisplayName', sprintf('Group %d', gp_idx));
end

xlabel('Prestress scale factor');
ylabel('GRF_z at 30mm displacement (N)');
title('Ground Reaction Force at 30mm - All String Groups', 'FontSize', 16);
legend('Location', 'best', 'FontSize', 12);
hold off;

exportgraphics(gcf, fullfile(save_dir, 'GRF_30mm_all_groups.png'), 'Resolution', 300);
close(gcf);

%% Groups 6 and 8

save_dir = savePath;

scale_factors = linspace(1.0, 1.5, 6);
colors = parula(numel(scale_factors));

sweep_gps = [6, 8];
K_store          = zeros(numel(sweep_gps), numel(scale_factors));
GRF_at_30mm      = zeros(numel(sweep_gps), numel(scale_factors));
GRF_store_indiv  = zeros(numel(sweep_gps), numel(scale_factors), substep);
disp_store_indiv = zeros(numel(sweep_gps), numel(scale_factors), substep);

for gi = 1:numel(sweep_gps)
    gp_idx = sweep_gps(gi);

    figure; hold on;
    title(sprintf('Ground Reaction Forces - Group %d Prestress Sweep', gp_idx), 'FontSize', 16);

    for si = 1:numel(scale_factors)

        q_gp_i = q_gp;
        q_gp_i(gp_idx) = q_gp(gp_idx) * scale_factors(si);

        q_i    = Gp * q_gp_i;
        t_i    = diag(l) * q_i;
        l0_i   = E.*A.*l ./ (t_i + E.*A);
        mass_i = rho .* A .* l0_i;

        gp_temp   = gr{gp_idx};
        k_gp_temp   = element_axial_stiffness(C(gp_temp,:), N(:), E(gp_temp), A(gp_temp), t_i(gp_temp));
        K_gp   = mean(k_gp_temp);
        K_store(gi, si) = K_gp;

        [w_t_i, dnb_t_i, l0_t_i, Ia_i, Ib_i] = tenseg_load_prestress( ...
            substep, ind_w, w, ind_dnb, dnb0, ind_dl0, dl0, ...
            l0_i, b, gravity, [0;0;-9.8], C, mass_i);

        data_i.N=N; data_i.C=C; data_i.ne=ne; data_i.nn=nn;
        data_i.Ia=Ia_i; data_i.Ib=Ib_i;
        data_i.E=E; data_i.A=A; data_i.l0=l0_i;
        data_i.index_b=index_b; data_i.index_s=index_s;
        data_i.consti_data=consti_data; data_i.material=material;
        data_i.w_t=w_t_i; data_i.dnb_t=dnb_t_i; data_i.l0_t=l0_t_i;
        data_i.substep=substep;
        data_out_i = static_solver2(data_i);

        t_t_i = data_out_i.t_out;
        n_t_i = data_out_i.n_out;

        z_idx   = [3*12, 3*13, 3*14];
        GRF_z_i = zeros(1, substep);
        for s = 1:substep
            N_s = reshape(n_t_i(:,s), 3, nn);
            t_s = t_t_i(:,s);
            F_nodal = zeros(3*nn, 1);
            for e = 1:ne
                h  = find(C(e,:) ==  1);
                ti = find(C(e,:) == -1);
                dN = N_s(:,h) - N_s(:,ti);
                u  = dN / norm(dN);
                F_nodal(3*ti-2:3*ti) = F_nodal(3*ti-2:3*ti) + t_s(e)*u;
                F_nodal(3*h-2:3*h)   = F_nodal(3*h-2:3*h)   - t_s(e)*u;
            end
            GRF_z_i(s) = -sum(F_nodal(z_idx));
        end

        top_z_idx = 3*(1:3);
        disp_z_i  = mean(n_t_i(top_z_idx,:), 1) - mean(N(3, 1:3));
        [~, idx_30] = min(abs(disp_z_i*1000 - (-30)));
        GRF_at_30mm(gi, si)         = GRF_z_i(idx_30);
        GRF_store_indiv(gi, si, :)  = GRF_z_i;
        disp_store_indiv(gi, si, :) = disp_z_i;

        plot(-disp_z_i*1000, GRF_z_i, 'Color', colors(si,:), ...
             'DisplayName', sprintf('%.2fx Pretension', scale_factors(si)));
    end

    xlabel('Vertical displacement (mm)');
    ylabel('Total GRF (N)');
    legend('Location', 'best', 'FontSize', 12);
    ylim([0 600]);
    hold off;

    exportgraphics(gcf, fullfile(save_dir, sprintf('vertical_stiffness_group%02d.png', gp_idx)), 'Resolution', 300);
    close(gcf);
end

%% Export per-group stiffness sweep to Excel
row_labels = arrayfun(@(g) sprintf('Group %d', g), sweep_gps, 'UniformOutput', false)';
col_labels = arrayfun(@(s) sprintf('Scale %.2f', s), scale_factors, 'UniformOutput', false);
excel_table = [{'Group'}, col_labels; row_labels, num2cell(K_store)];
writecell(excel_table, fullfile(save_dir, 'stiffness_vs_prestress.xlsx'), ...
    'Sheet', 'Individual Groups');
fprintf('Stiffness data written to: %s\n', fullfile(save_dir, 'stiffness_vs_prestress.xlsx'));

figure; hold on;
group_colors = lines(numel(sweep_gps));

for gi = 1:numel(sweep_gps)
    gp_idx = sweep_gps(gi);
    plot(scale_factors, K_store(gi, :), '-o', ...
         'Color', group_colors(gi, :), ...
         'DisplayName', sprintf('Group %d', gp_idx));
end

xlabel('Prestress scale factor');
ylabel('Axial stiffness K (N/m)');
title('K vs Prestress Scale - All String Groups', 'FontSize', 16);
legend('Location', 'best', 'FontSize', 12);
hold off;

exportgraphics(gcf, fullfile(save_dir, 'K_trend_all_groups.png'), 'Resolution', 300);
close(gcf);


K_store_indiv         = K_store;       % save per-group results before overwrite
GRF_at_30mm_indiv     = GRF_at_30mm;  % save per-group GRF@30mm before overwrite

%% simultaneous sweep - groups 6, 8 scaled together

save_dir = savePath;

colors         = parula(numel(scale_factors));
sweep_groups   = [6, 8];

GRF_at_30mm   = zeros(1, numel(scale_factors));
K_store       = zeros(numel(sweep_groups), numel(scale_factors));
GRF_store_sim  = zeros(numel(scale_factors), substep);
disp_store_sim = zeros(numel(scale_factors), substep);

figure; hold on;
title('Ground Reaction Forces - Groups 6, 8 Scaled Simultaneously', 'FontSize', 16);

for si = 1:numel(scale_factors)

    q_gp_i = q_gp;
    for gp_idx = sweep_groups
        q_gp_i(gp_idx) = q_gp(gp_idx) * scale_factors(si);
    end

    q_i    = Gp * q_gp_i;
    t_i    = diag(l) * q_i;
    l0_i   = E.*A.*l ./ (t_i + E.*A);
    mass_i = rho .* A .* l0_i;

    for k = 1:numel(sweep_groups)
        gp_temp        = gr{sweep_groups(k)};
        k_temp         = element_axial_stiffness(C(gp_temp,:), N(:), E(gp_temp), A(gp_temp), t_i(gp_temp));
        K_store(k, si) = mean(k_temp);
    end

    [w_t_i, dnb_t_i, l0_t_i, Ia_i, Ib_i] = tenseg_load_prestress( ...
        substep, ind_w, w, ind_dnb, dnb0, ind_dl0, dl0, ...
        l0_i, b, gravity, [0;0;-9.8], C, mass_i);

    data_i.N=N; data_i.C=C; data_i.ne=ne; data_i.nn=nn;
    data_i.Ia=Ia_i; data_i.Ib=Ib_i;
    data_i.E=E; data_i.A=A; data_i.l0=l0_i;
    data_i.index_b=index_b; data_i.index_s=index_s;
    data_i.consti_data=consti_data; data_i.material=material;
    data_i.w_t=w_t_i; data_i.dnb_t=dnb_t_i; data_i.l0_t=l0_t_i;
    data_i.substep=substep;
    data_out_i = static_solver2(data_i);

    fprintf('scale=%.2f  residual=%.2e  converged=%d\n', ...
        scale_factors(si), data_out_i.Fpn_out(end), data_out_i.Fpn_out(end) < 1e-4);

    t_t_i = data_out_i.t_out;
    n_t_i = data_out_i.n_out;

    z_idx   = [3*12, 3*13, 3*14];
    GRF_z_i = zeros(1, substep);
    for s = 1:substep
        N_s     = reshape(n_t_i(:,s), 3, nn);
        t_s     = t_t_i(:,s);
        F_nodal = zeros(3*nn, 1);
        for e = 1:ne
            h  = find(C(e,:) ==  1);
            ti = find(C(e,:) == -1);
            dN = N_s(:,h) - N_s(:,ti);
            u  = dN / norm(dN);
            F_nodal(3*ti-2:3*ti) = F_nodal(3*ti-2:3*ti) + t_s(e)*u;
            F_nodal(3*h-2:3*h)   = F_nodal(3*h-2:3*h)   - t_s(e)*u;
        end
        GRF_z_i(s) = -sum(F_nodal(z_idx));
    end

    top_z_idx = 3*(1:3);
    disp_z_i  = mean(n_t_i(top_z_idx,:), 1) - mean(N(3, 1:3));

    [~, idx_30]       = min(abs(disp_z_i*1000 - (-30)));
    GRF_at_30mm(si)       = GRF_z_i(idx_30);
    GRF_store_sim(si, :)  = GRF_z_i;
    disp_store_sim(si, :) = disp_z_i;

    plot(-disp_z_i*1000, GRF_z_i, 'Color', colors(si,:), ...
         'DisplayName', sprintf('%.2fx Pretension', scale_factors(si)));
end

xlabel('Vertical displacement (mm)');
ylabel('Total GRF (N)');
legend('Location', 'best', 'FontSize', 12);
ylim([0 600]);
hold off;
exportgraphics(gcf, fullfile(save_dir, 'vertical_stiffness_simultaneous.png'), 'Resolution', 300);
close(gcf);

figure;
plot(scale_factors, GRF_at_30mm, '-o', 'LineWidth', 1.5);
xlabel('Prestress scale factor');
ylabel('GRF_z at 30 mm displacement (N)');
title('Ground Reaction at 30 mm - Groups 6, 8 Simultaneous Sweep', 'FontSize', 16);
ylim([0 600]);
exportgraphics(gcf, fullfile(save_dir, 'GRF_30mm_simultaneous.png'), 'Resolution', 300);
close(gcf);

figure; hold on;
group_colors = lines(numel(sweep_groups));
for k = 1:numel(sweep_groups)
    plot(scale_factors, K_store(k,:), '-o', ...
         'Color', group_colors(k,:), ...
         'DisplayName', sprintf('Group %d', sweep_groups(k)));
end
xlabel('Prestress scale factor');
ylabel('Axial stiffness K (N/m)');
title('K vs Prestress Scale - Groups 6, 8', 'FontSize', 16);
legend('Location', 'best', 'FontSize', 12);
ylim([0 inf]);
hold off;
exportgraphics(gcf, fullfile(save_dir, 'K_trend_simultaneous.png'), 'Resolution', 300);
close(gcf);

%% Append simultaneous sweep stiffness to same Excel file
row_labels_sim = arrayfun(@(g) sprintf('Group %d', g), sweep_groups, 'UniformOutput', false)';
col_labels_sim = arrayfun(@(s) sprintf('Scale %.2f', s), scale_factors, 'UniformOutput', false);
excel_table_sim = [{'Group'}, col_labels_sim; row_labels_sim, num2cell(K_store)];
writecell(excel_table_sim, fullfile(save_dir, 'stiffness_vs_prestress.xlsx'), ...
    'Sheet', 'Simultaneous Groups 4-6-8-10');

K_store_sim         = K_store;       % save simultaneous results
GRF_at_30mm_sim     = GRF_at_30mm;  % save simultaneous GRF@30mm


%% Individual group sweep - Groups 6 and 8, scale 0.5→1.5 (step 0.1)

save_dir_ind = savePath;

scale_factors_ind = 0.5 : 0.1 : 1.5;
colors_ind        = parula(numel(scale_factors_ind));
sweep_gps_ind     = [6, 8];

K_store_ind     = zeros(numel(sweep_gps_ind), numel(scale_factors_ind));
GRF_at_30mm_ind = zeros(numel(sweep_gps_ind), numel(scale_factors_ind));
GRF_store_ind   = zeros(numel(sweep_gps_ind), numel(scale_factors_ind), substep);
disp_store_ind  = zeros(numel(sweep_gps_ind), numel(scale_factors_ind), substep);

for gi = 1:numel(sweep_gps_ind)
    gp_idx = sweep_gps_ind(gi);

    fig_grf = figure; hold on;
    title(sprintf('Ground Reaction Forces - Group %d', gp_idx), 'FontSize', 16);

    for si = 1:numel(scale_factors_ind)

        q_gp_i = q_gp;
        q_gp_i(gp_idx) = q_gp(gp_idx) * scale_factors_ind(si);

        q_i    = Gp * q_gp_i;
        t_i    = diag(l) * q_i;
        l0_i   = E.*A.*l ./ (t_i + E.*A);
        mass_i = rho .* A .* l0_i;

        gp_temp             = gr{gp_idx};
        k_temp              = element_axial_stiffness(C(gp_temp,:), N(:), E(gp_temp), A(gp_temp), t_i(gp_temp));
        K_store_ind(gi, si) = mean(k_temp);

        [w_t_i, dnb_t_i, l0_t_i, Ia_i, Ib_i] = tenseg_load_prestress( ...
            substep, ind_w, w, ind_dnb, dnb0, ind_dl0, dl0, ...
            l0_i, b, gravity, [0;0;-9.8], C, mass_i);

        data_i.N=N; data_i.C=C; data_i.ne=ne; data_i.nn=nn;
        data_i.Ia=Ia_i; data_i.Ib=Ib_i;
        data_i.E=E; data_i.A=A; data_i.l0=l0_i;
        data_i.index_b=index_b; data_i.index_s=index_s;
        data_i.consti_data=consti_data; data_i.material=material;
        data_i.w_t=w_t_i; data_i.dnb_t=dnb_t_i; data_i.l0_t=l0_t_i;
        data_i.substep=substep;
        data_out_i = static_solver2(data_i);

        fprintf('Group %d  scale=%.2f  residual=%.2e  converged=%d\n', ...
            gp_idx, scale_factors_ind(si), data_out_i.Fpn_out(end), data_out_i.Fpn_out(end) < 1e-4);

        t_t_i = data_out_i.t_out;
        n_t_i = data_out_i.n_out;

        z_idx   = [3*12, 3*13, 3*14];
        GRF_z_i = zeros(1, substep);
        for s = 1:substep
            N_s     = reshape(n_t_i(:,s), 3, nn);
            t_s     = t_t_i(:,s);
            F_nodal = zeros(3*nn, 1);
            for e = 1:ne
                h  = find(C(e,:) ==  1);
                ti = find(C(e,:) == -1);
                dN = N_s(:,h) - N_s(:,ti);
                u  = dN / norm(dN);
                F_nodal(3*ti-2:3*ti) = F_nodal(3*ti-2:3*ti) + t_s(e)*u;
                F_nodal(3*h-2:3*h)   = F_nodal(3*h-2:3*h)   - t_s(e)*u;
            end
            GRF_z_i(s) = -sum(F_nodal(z_idx));
        end

        top_z_idx = 3*(1:3);
        disp_z_i  = mean(n_t_i(top_z_idx,:), 1) - mean(N(3, 1:3));

        [~, idx_30]              = min(abs(disp_z_i*1000 - (-30)));
        GRF_at_30mm_ind(gi, si)  = GRF_z_i(idx_30);
        GRF_store_ind(gi, si, :) = GRF_z_i;
        disp_store_ind(gi, si,:) = disp_z_i;

        plot(-disp_z_i*1000, GRF_z_i, 'Color', colors_ind(si,:), ...
             'DisplayName', sprintf('%.2fx Pretension', scale_factors_ind(si)));
        figure(fig_grf);
    end

    xlabel('Vertical displacement (mm)');
    ylabel('Total GRF (N)');
    ylim([0 600]);
    legend('Location', 'best', 'FontSize', 12);
    hold off;
    exportgraphics(gcf, fullfile(save_dir_ind, sprintf('ind_sweep_group%02d_GRF.png', gp_idx)), 'Resolution', 300);
    close(gcf);
end

figure; hold on;
group_colors_ind = lines(numel(sweep_gps_ind));
for gi = 1:numel(sweep_gps_ind)
    plot(scale_factors_ind, GRF_at_30mm_ind(gi,:), '-o', ...
         'Color', group_colors_ind(gi,:), ...
         'DisplayName', sprintf('Group %d', sweep_gps_ind(gi)));
end
xlabel('Prestress scale factor');
ylabel('GRF_z at 30 mm displacement (N)');
title('GRF at 30 mm - Individual Group Sweep (0.5× to 1.5×)', 'FontSize', 16);
legend('Location', 'best', 'FontSize', 12);
hold off;
exportgraphics(gcf, fullfile(save_dir_ind, 'ind_sweep_GRF30mm.png'), 'Resolution', 300);
close(gcf);

figure; hold on;
for gi = 1:numel(sweep_gps_ind)
    plot(scale_factors_ind, K_store_ind(gi,:), '-o', ...
         'Color', group_colors_ind(gi,:), ...
         'DisplayName', sprintf('Group %d', sweep_gps_ind(gi)));
end
xlabel('Prestress scale factor');
ylabel('Axial stiffness K (N/m)');
title('K vs Prestress Scale - Individual Group Sweep (0.5× to 1.5×)', 'FontSize', 16);
legend('Location', 'best', 'FontSize', 12);
hold off;
exportgraphics(gcf, fullfile(save_dir_ind, 'ind_sweep_K.png'), 'Resolution', 300);
close(gcf);

%% Simultaneous sweep - Groups 6 & 8 together, scale 0.5→1.5 (step 0.1)

scale_factors_sim = 0.5 : 0.1 : 1.5;
colors_sim        = parula(numel(scale_factors_sim));
save_dir_sim = savePath;

GRF_at_30mm_sim_ind = zeros(1, numel(scale_factors_sim));
K_store_sim_ind     = zeros(numel(sweep_gps_ind), numel(scale_factors_sim));
GRF_store_sim_ind   = zeros(numel(scale_factors_sim), substep);
disp_store_sim_ind  = zeros(numel(scale_factors_sim), substep);

fig_sim = figure; hold on;
title('Ground Reaction Forces - Groups 6 & 8 Simultaneous', 'FontSize', 16);

for si = 1:numel(scale_factors_sim)

    q_gp_i = q_gp;
    for gp_idx = sweep_gps_ind
        q_gp_i(gp_idx) = q_gp(gp_idx) * scale_factors_sim(si);
    end

    q_i    = Gp * q_gp_i;
    t_i    = diag(l) * q_i;
    l0_i   = E.*A.*l ./ (t_i + E.*A);
    mass_i = rho .* A .* l0_i;

    for k = 1:numel(sweep_gps_ind)
        gp_temp                 = gr{sweep_gps_ind(k)};
        k_temp                  = element_axial_stiffness(C(gp_temp,:), N(:), E(gp_temp), A(gp_temp), t_i(gp_temp));
        K_store_sim_ind(k, si)  = mean(k_temp);
    end

    [w_t_i, dnb_t_i, l0_t_i, Ia_i, Ib_i] = tenseg_load_prestress( ...
        substep, ind_w, w, ind_dnb, dnb0, ind_dl0, dl0, ...
        l0_i, b, gravity, [0;0;-9.8], C, mass_i);

    data_i.N=N; data_i.C=C; data_i.ne=ne; data_i.nn=nn;
    data_i.Ia=Ia_i; data_i.Ib=Ib_i;
    data_i.E=E; data_i.A=A; data_i.l0=l0_i;
    data_i.index_b=index_b; data_i.index_s=index_s;
    data_i.consti_data=consti_data; data_i.material=material;
    data_i.w_t=w_t_i; data_i.dnb_t=dnb_t_i; data_i.l0_t=l0_t_i;
    data_i.substep=substep;
    data_out_i = static_solver2(data_i);

    fprintf('Sim  scale=%.2f  residual=%.2e  converged=%d\n', ...
        scale_factors_sim(si), data_out_i.Fpn_out(end), data_out_i.Fpn_out(end) < 1e-4);

    t_t_i = data_out_i.t_out;
    n_t_i = data_out_i.n_out;

    z_idx   = [3*12, 3*13, 3*14];
    GRF_z_i = zeros(1, substep);
    for s = 1:substep
        N_s     = reshape(n_t_i(:,s), 3, nn);
        t_s     = t_t_i(:,s);
        F_nodal = zeros(3*nn, 1);
        for e = 1:ne
            h  = find(C(e,:) ==  1);
            ti = find(C(e,:) == -1);
            dN = N_s(:,h) - N_s(:,ti);
            u  = dN / norm(dN);
            F_nodal(3*ti-2:3*ti) = F_nodal(3*ti-2:3*ti) + t_s(e)*u;
            F_nodal(3*h-2:3*h)   = F_nodal(3*h-2:3*h)   - t_s(e)*u;
        end
        GRF_z_i(s) = -sum(F_nodal(z_idx));
    end

    top_z_idx = 3*(1:3);
    disp_z_i  = mean(n_t_i(top_z_idx,:), 1) - mean(N(3, 1:3));

    [~, idx_30]                 = min(abs(disp_z_i*1000 - (-30)));
    GRF_at_30mm_sim_ind(si)     = GRF_z_i(idx_30);
    GRF_store_sim_ind(si, :)    = GRF_z_i;
    disp_store_sim_ind(si, :)   = disp_z_i;

    plot(-disp_z_i*1000, GRF_z_i, 'Color', colors_sim(si,:), ...
         'DisplayName', sprintf('%.2fx Pretension', scale_factors_sim(si)));
    figure(fig_sim);
end

xlabel('Vertical displacement (mm)');
ylabel('Total GRF (N)');
legend('Location', 'best', 'FontSize', 12);
hold off;
fprintf('Saving sim graphs to: %s\n', save_dir_sim);
exportgraphics(gcf, fullfile(save_dir_sim, 'sim_sweep_GRF.png'), 'Resolution', 300);
close(gcf);

figure;
plot(scale_factors_sim, GRF_at_30mm_sim_ind, '-o', 'LineWidth', 1.5);
xlabel('Prestress scale factor');
ylabel('GRF_z at 30 mm displacement (N)');
title('GRF at 30 mm - Groups 6 & 8 Simultaneous (0.5× to 1.5×)', 'FontSize', 16);
exportgraphics(gcf, fullfile(save_dir_sim, 'sim_sweep_GRF30mm.png'), 'Resolution', 300);
close(gcf);

figure; hold on;
group_colors_sim = lines(numel(sweep_gps_ind));
for k = 1:numel(sweep_gps_ind)
    plot(scale_factors_sim, K_store_sim_ind(k,:), '-o', ...
         'Color', group_colors_sim(k,:), ...
         'DisplayName', sprintf('Group %d', sweep_gps_ind(k)));
end
xlabel('Prestress scale factor');
ylabel('Axial stiffness K (N/m)');
title('K vs Prestress Scale - Groups 6 & 8 Simultaneous (0.5× to 1.5×)', 'FontSize', 16);
legend('Location', 'best', 'FontSize', 12);
hold off;
exportgraphics(gcf, fullfile(save_dir_sim, 'sim_sweep_K.png'), 'Resolution', 300);
close(gcf);

%% GRF > 0 plots - Group 6, Group 8, Simultaneous

pos_cases = {
    'Group 6',            squeeze(GRF_store_ind(1,:,:)),  squeeze(disp_store_ind(1,:,:)),  'posGRF_group06.png',  scale_factors_ind,  colors_ind,  save_dir_ind;
    'Group 8',            squeeze(GRF_store_ind(2,:,:)),  squeeze(disp_store_ind(2,:,:)),  'posGRF_group08.png',  scale_factors_ind,  colors_ind,  save_dir_ind;
    'Groups 6 & 8 Sim',  GRF_store_sim_ind,              disp_store_sim_ind,              'posGRF_sim.png',      scale_factors_sim,  colors_sim,  save_dir_sim;
};

for pc = 1:size(pos_cases, 1)
    case_label  = pos_cases{pc, 1};
    GRF_all     = pos_cases{pc, 2};
    disp_all    = pos_cases{pc, 3};
    fname       = pos_cases{pc, 4};
    sf_pc       = pos_cases{pc, 5};
    clrs_pc     = pos_cases{pc, 6};
    sdir_pc     = pos_cases{pc, 7};

    figure; hold on;
    title(sprintf('%s', case_label), 'FontSize', 16);

    for si = 1:numel(sf_pc)
        grf_curve  = GRF_all(si, :);
        disp_curve = -disp_all(si, :) * 1000;
        mask       = grf_curve >= 0;
        if ~any(mask), continue; end

        idx_pos = find(mask);
        d_pos   = disp_curve(idx_pos);
        g_pos   = grf_curve(idx_pos);

        if idx_pos(1) > 1
            d_neg  = disp_curve(idx_pos(1) - 1);
            g_neg  = grf_curve(idx_pos(1) - 1);
            d_zero = d_neg + (0 - g_neg) / (g_pos(1) - g_neg) * (d_pos(1) - d_neg);
            d_plot = [d_zero, d_pos];
            g_plot = [0,      g_pos];
        else
            d_plot = d_pos;
            g_plot = g_pos;
        end

        plot(d_plot, g_plot, 'Color', clrs_pc(si,:), ...
             'LineWidth', 1.5, 'DisplayName', sprintf('scale = %.2f', sf_pc(si)));
    end

    xlabel('Vertical displacement (mm)');
    ylabel('GRF (N)');
    if pc <= 2, ylim([0 600]); end
    legend('Location', 'best', 'FontSize', 12);
    hold off;
    exportgraphics(gcf, fullfile(sdir_pc, fname), 'Resolution', 300);
    close(gcf);
end


%% Overall prestress scale sweep (0.8× to 2.0× of min_valid_scale) - lower than baseline pretension

overall_scales = linspace(0.8, 2.0, 13);   
colors_ov = parula(numel(overall_scales));

figure; hold on;

for oi = 1:numel(overall_scales)
    sf_ov = overall_scales(oi);

    % z is already z_unit * min_valid_scale, so z*sf_ov = z_unit * min_valid_scale * sf_ov
    z_ov    = z * sf_ov;
    q_gp_ov = V2 * z_ov;
    q_ov    = Gp * q_gp_ov;
    t_ov    = diag(l) * q_ov;
    l0_ov   = E.*A.*l ./ (t_ov + E.*A);
    mass_ov = rho .* A .* l0_ov;

    [w_t_ov, dnb_t_ov, l0_t_ov, Ia_ov, Ib_ov] = tenseg_load_prestress( ...
        substep, ind_w, w, ind_dnb, dnb0, ind_dl0, dl0, ...
        l0_ov, b, gravity, [0;0;-9.8], C, mass_ov);

    data_ov.N=N; data_ov.C=C; data_ov.ne=ne; data_ov.nn=nn;
    data_ov.Ia=Ia_ov; data_ov.Ib=Ib_ov;
    data_ov.E=E; data_ov.A=A; data_ov.l0=l0_ov;
    data_ov.index_b=index_b; data_ov.index_s=index_s;
    data_ov.consti_data=consti_data; data_ov.material=material;
    data_ov.w_t=w_t_ov; data_ov.dnb_t=dnb_t_ov; data_ov.l0_t=l0_t_ov;
    data_ov.substep=substep;
    data_out_ov = static_solver2(data_ov);

    t_t_ov = data_out_ov.t_out;
    n_t_ov = data_out_ov.n_out;

    GRF_z_ov = zeros(1, substep);
    for s = 1:substep
        N_s     = reshape(n_t_ov(:,s), 3, nn);
        t_s     = t_t_ov(:,s);
        F_nodal = zeros(3*nn, 1);
        for e = 1:ne
            h  = find(C(e,:) ==  1);
            ti = find(C(e,:) == -1);
            dN = N_s(:,h) - N_s(:,ti);
            u  = dN / norm(dN);
            F_nodal(3*ti-2:3*ti) = F_nodal(3*ti-2:3*ti) + t_s(e)*u;
            F_nodal(3*h-2:3*h)   = F_nodal(3*h-2:3*h)   - t_s(e)*u;
        end
        GRF_z_ov(s) = -sum(F_nodal([3*12, 3*13, 3*14]));
    end

    disp_z_ov = mean(n_t_ov(3*(1:3),:), 1) - mean(N(3, 1:3));

    plot(-disp_z_ov*1000, GRF_z_ov, 'Color', colors_ov(oi,:), 'LineWidth', 1.5, ...
         'DisplayName', sprintf('%.2f×', sf_ov));
end

xlabel('Vertical displacement (mm)');
ylabel('Total GRF (N)');
title('Vertical Stiffness - Initial Prestress Scale Sweep', 'FontSize', 16);
legend('Location', 'best', 'FontSize', 12);
hold off;

% %% Plot final configuration
% tenseg_plot_catenary(reshape(n_t(:,end),3,[]),C_b,C_s,[],[],[0,0],[],[],l0_t(index_s,end));

if false % disabled: animation (slow video rendering)
%% Animate initial-case motion and save video

anim_path = fullfile(savePath, 'initial_case_motion.mp4');
v         = VideoWriter(anim_path, 'MPEG-4');
v.FrameRate = 8;
open(v);

fig_anim = figure('Visible', 'on');
for s = 1:substep
    N_s = reshape(n_t(:, s), 3, nn);
    clf(fig_anim);
    figure(fig_anim);
    tenseg_plot_catenary(N_s, C_b, C_s, [], [], [0 0], [], [], l0_t(index_s, s));
    view(-37.5, 20);
    axis vis3d;
    title(sprintf('Initial case - substep %d / %d  |  GRF_z = %.2f N', ...
                  s, substep, GRF_z(s)), 'FontSize', 16);
    xlabel('X (m)'); ylabel('Y (m)'); zlabel('Z (m)');
    drawnow;
    writeVideo(v, getframe(fig_anim));
end

close(v);
close(fig_anim);
fprintf('Motion video saved: %s\n', anim_path);
end % animation disabled

%% save output data
if savedata==1
    save(fullfile(savePath,['tower_static_',material{1},'.mat']));
end

% %% make video
% name=fullfile(savePath,['tower_',material{1},'_slack_',num2str(material{2})]);
% tenseg_video_slack(n_t,C_b,C_s,l0_t,index_s,[],[],[],min(substep,50),name,savevideo,material{2});

% %% Check per-node z-reactions
% F_nodal(3*12), F_nodal(3*13), F_nodal(3*14)