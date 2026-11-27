close all;
clear;
clc;

%% =============================
% 基本参数
% =============================

theta  = 15;
theta1 = 20;
m = 1;

c = 3e8;                                               % 光速
n0 = 1.25;                                             % 折射率
lambda0 = c/27e9;                                      % 入射波长
A = 1;                                                 % 介电扰动基线
k0 = 2*pi/lambda0;                                     % 波矢
omega0 = 2*pi*27e9;                                    % 角频率
k_gw = n0*k0;                                          % 导波波矢
Omega = m*2*pi*20e3;                                   % 调制角频率

Nt = 100;
Nx = 82;

P  = lambda0 / (n0 - sin(theta*pi/180));
P2 = lambda0 / (n0 - sin(theta1*pi/180));

k  = 2*pi/P;
k2 = 2*pi/P2;


%% =============================
% 时空网格
% =============================

x = linspace(0,0.082,Nx);
t = linspace(0,1/20e3,Nt);

E = zeros(Nt,Nx);


%% =============================
% 构造调制矩阵
% =============================

for j = 1:Nx

    tau = 0.5*(1 + cos(k*x(j)));
    t_limit = floor(tau*Nt);

    for i = 1:Nt
        % E(i,j) = 1/2 * ...
        %     (1 + cos(Omega*t(i) + k*x(j)));
E(i,j) = 1/2 * ...
            (1 + cos(k*x(j)));

        % E(i,j) = 1/3 * ...
        %     (1 + cos(k*x(j)) + cos(k2*x(j)));

    end

end


%% =============================
% 调制矩阵显示
% =============================

figure;

imagesc(E);

axis tight;
axis off;

cb = colorbar;
cb.Ticks = [];
cb.TickLabels = {};
cb.Label.String = '';
cb.Box = 'off';

title('');
xlabel('');
ylabel('');

set(gcf,'Color','w');


%% =============================
% 相位映射
% =============================

gamma = 1.4;

E = E .* exp(1i*gamma.*E);


%% =============================
% 时间方向复制
% =============================

E_out = repmat(E,5,1);


%% =============================
% 二维傅里叶变换
% =============================

T = 1/20e3;

mm = 5000;                      % 时间频域采样
nn = 5000;                      % 空间频域采样

N = Nt;
n = Nx;

t = linspace(0,5*T,5*Nt);
x = linspace(0,0.082,Nx);

delta_x = x(2)-x(1);
delta_t = t(2)-t(1);


%% =============================
% 频率轴
% =============================

f_t = (-(N)/2 : 1/(mm/N) : N/2-1) ...
      / (N*delta_t);

f_x = (-n/2 : 1/(nn/n) : n/2-1) ...
      / (n*delta_x);

[f_X,f_T] = meshgrid(f_x,f_t);


%% =============================
% 矩阵形式 Fourier transform
% =============================

Matrix_1 = exp(-1j*2*pi*(f_x' * x));

Matrix_2 = exp(-1j*2*pi*(t' * f_t));

SCT_out_fft = ...
    Matrix_1 * E_out' * Matrix_2 ...
    .* delta_t .* delta_x;


%% =============================
% 幅度与相位
% =============================

abs_SCT_out_fft = abs(SCT_out_fft');

angle_SCT_out_fft = angle(SCT_out_fft');


%% =============================
% 转换为 dB
% =============================

SCT_fft_dB_max = max(abs(SCT_out_fft(:)));

SCT_fft_dB = ...
    20*log10(abs(SCT_out_fft) ./ ...
    SCT_fft_dB_max + eps);

SCT_fft_dB = SCT_fft_dB';

SCT_fft_dB = ...
    SCT_fft_dB - max(SCT_fft_dB(:));

SCT_fft_dB = max(SCT_fft_dB,-40);


%% =============================
% k → θ
% =============================

f_theta = asin( ...
    (k_gw - f_X*2*pi)/k0 ...
    ) / pi * 180;


%% =============================
% 角度-频率二维图
% =============================

figure;

pcolor( ...
    real(f_theta), ...
    f_T/20e3, ...
    SCT_fft_dB);

ylim([-3 3]);
xlim([-90 90]);

shading interp;

box on;

set(gca,'LineWidth',1.25);

colorbar;

colormap(jet);


%% =====================================================
% 多个 Floquet 阶方向图
% =====================================================

target_vals = [-2 -1 0 1 2];

y_vals = f_T(:,1)/20e3;

x_axis = real(f_theta(1,:));


%% 初始化

y_data = zeros( ...
    length(target_vals), ...
    length(x_axis));


%% 提取对应 Floquet 阶

for i = 1:length(target_vals)

    [~,idx] = min( ...
        abs(y_vals-target_vals(i)));

    y_data(i,:) = ...
        SCT_fft_dB(idx,:);

end


%% =============================
% 角度转换
% =============================

theta_deg = x_axis;

theta_rad = deg2rad(theta_deg);


%% 只保留 -90° ~ 90°

valid_idx = ...
    theta_deg > -90 & ...
    theta_deg < 90;

theta_rad = ...
    theta_rad(valid_idx);

y_data_clipped = ...
    y_data(:,valid_idx);


%% =============================
% 极坐标方向图
% =============================

figure;

polaraxes;

hold on;

colors = lines(length(target_vals));


for i = 1:length(target_vals)

    polarplot( ...
        theta_rad, ...
        y_data_clipped(i,:), ...
        'LineWidth',1.5, ...
        'Color',colors(i,:), ...
        'DisplayName', ...
        ['m' num2str(target_vals(i))]);

end


%% 图例

lgd = legend('Location','northeast');

lgd.Position = ...
    [0.85 0.75 0.1 0.1];

set(lgd,'Box','off');


%% 极坐标设置

rlim([-30 0]);

thetalim([-90 90]);

pax = gca;

pax.ThetaDir = 'clockwise';

pax.ThetaZeroLocation = 'top';

pax.RColor = 'k';

pax.FontSize = 12;

pax.RMinorTick = 'on';

pax.ThetaTick = ...
    [-90 -60 -30 0 30 60 90];

pax.RTick = ...
    [-30 -20 -10 0];

pax.RTickLabel = ...
    {'-30dB','','','0dB'};



%% =====================================================
% 最终方向图
% =====================================================
% 这里修改为最终只保留 180 个角度数据点
% =====================================================

target_order = 0;

% target_order = -1;
% target_order = 1;


%% =============================
% 归一化频率轴
% =============================

freq_axis = f_t/20e3;


%% 找到目标频率阶数

[~,idx_f] = ...
    min(abs(freq_axis-target_order));


%% =============================
% 空间频率 → 辐射角
% =============================

u_axis = ...
    (k_gw - f_x*2*pi)/k0;


%% 只保留物理辐射区域

valid = abs(u_axis) <= 1;


%% 原始角度方向图

theta_axis = ...
    asind(u_axis(valid));

I_theta_dB = ...
    SCT_fft_dB(idx_f,valid);


%% =============================
% 按角度排序
% =============================

[theta_axis,idx_sort] = ...
    sort(theta_axis);

I_theta_dB = ...
    I_theta_dB(idx_sort);


%% =============================
% 去掉可能重复的角度点
% =============================

[theta_axis,idx_unique] = ...
    unique(theta_axis);

I_theta_dB = ...
    I_theta_dB(idx_unique);


%% =============================
% 归一化
% =============================

I_theta_dB = ...
    I_theta_dB - max(I_theta_dB);


%% 限制动态范围

I_theta_dB = ...
    max(I_theta_dB,-40);


%% =====================================================
% ★★★ 重采样成严格180个数据点 ★★★
% =====================================================

N_angle = 180;

theta_plot = linspace( ...
    max(-90,min(theta_axis)), ...
    min(90,max(theta_axis)), ...
    N_angle);


%% 线性插值得到180个幅度点

I_theta_plot = interp1( ...
    theta_axis, ...
    I_theta_dB, ...
    theta_plot, ...
    'linear');


%% =============================
% 再次归一化
% =============================

I_theta_plot = ...
    I_theta_plot - max(I_theta_plot);


%% 限制最低值

I_theta_plot = ...
    max(I_theta_plot,-40);


%% =============================
% 检查数据点数量
% =============================

fprintf('方向图数据点数量 = %d\n',...
    length(theta_plot));


%% =============================
% 最终方向图
% =============================

figure;

plot( ...
    theta_plot, ...
    I_theta_plot, ...
    'LineWidth',1.8);

grid on;
box on;

xlabel('\theta / °');

ylabel('Normalized intensity / dB');

xlim([-90 90]);

ylim([-30 0]);

title( ...
    ['Radiation pattern at f / f_m = ',...
    num2str(target_order)]);


%% =============================
% 显示最终180个数据
% =============================

direction_data = ...
    [theta_plot(:), I_theta_plot(:)];

disp('最终方向图数据尺寸：');

disp(size(direction_data));

%% === 扫描 A: 取 theta=15° 处的强度 ===
A_list    = linspace(0.05,1,10);   % 0 -> 1, 共10个
theta_pick= 15;                 % 取值角度（度）
m_select  = 0;                  % 选取的时域谐波 m
val_at_15 = zeros(size(A_list));% 存放每个A的强度(dB)

for ai = 1:numel(A_list)
    A = A_list(ai);

    % ==== 生成 E(i,j)（与你原来的写法一致）====
    E = zeros(Nt, Nx);
    for j = 1:Nx
        for i = 1:Nt
            E(i, j) =  0.5*(1+A*cos(k * x(j)));
        end
    end
    gamma = 2.8;
    % 相位指数
    E = exp(1i * gamma .* E);
    % 时间重复 5 次（与你原代码一致）
    E_out = repmat(E, 5, 1);

    % ==== 2D 频谱（矩阵乘法 FFT，与你原代码一致）====
    T = 1/20e3;
    mm = 2000; nn = 2000;
    N = Nt; n = Nx;
    t5 = linspace(0,5*T,5*Nt);
    x1 = linspace(0,1*0.082,1*Nx);
    delta_x = x1(2) - x1(1);
    delta_t = t5(2) - t5(1);

    f_t = (-(N)/2:(1/(mm/(N))):(N)/2-1) / ( (N)*delta_t );
    f_x = (-n/2:(1/(nn/n)):n/2-1) / ( n*delta_x );

    Matrix_1 = exp(-1j .* 2 * pi .* (f_x' * x1));
    Matrix_2 = exp(-1j .* 2 * pi .* (t5' * f_t));
    SPEC = Matrix_1 * E_out' * Matrix_2 .* delta_t .* delta_x; % n×N
    SPEC = SPEC.';  % → N×n (和你后续使用一致)

    % dB 归一
    SPEC_max = max(abs(SPEC(:)));
    SPEC_dB  = 20*log10(abs(SPEC)/SPEC_max + eps);
    SPEC_abs = abs(SPEC)/SPEC_max;

    % 角度轴
    [f_X, f_T] = meshgrid(f_x, f_t);
    f_theta = asin((k_gw - f_X*2*pi)/k0) * 180/pi;  % 度

    % ==== 取 m=m_select、θ=theta_pick 的值 ====
    % 1) 在 f_T/20e3 上找到最接近 m_select 的那一行
    y_vals = f_T(:,1)/20e3;                 % m 轴
    [~, idx_m] = min(abs(y_vals - m_select));

    % 2) 在角度轴上取最接近 theta_pick 的列
    theta_axis = real(f_theta(1,:));        % 与各列共用
    [~, idx_th] = min(abs(theta_axis - theta_pick));

    % 3) 读取并保存
    val_at_15(ai) = SPEC_abs(idx_m, idx_th);

end
% max_val_at_15 = max(val_at_15);
% val_at_15 = val_at_15-max_val_at_15;

% 画 A-强度 曲线
figure; plot(A_list, val_at_15, 'o-','LineWidth',1.6);
grid on; xlabel('A'); ylabel('Intensity at \theta=15^\circ (dB)');
title(sprintf('m=%d, \\theta=%d^\\circ', m_select, theta_pick));
