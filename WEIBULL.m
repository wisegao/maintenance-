clc
clear all
close all

load outmax.mat
load outmin.mat

xu = outmax(:);
xl = outmin(:);

k_low = 1;
k_up  = 10;
tol   = 1e-6;

[al, bl, cl] = wblthree_mle_bisection(xl, k_low, k_up, tol);
[au, bu, cu] = wblthree_mle_bisection(xu, k_low, k_up, tol);

xi_l = xl - cl;
xi_u = xu - cu;

n = length(xl);

lnL_l = n*log(bl) - n*bl*log(al) + ...
        (bl-1)*sum(log(xi_l)) - ...
        sum((xi_l./al).^bl);

lnL_u = n*log(bu) - n*bu*log(au) + ...
        (bu-1)*sum(log(xi_u)) - ...
        sum((xi_u./au).^bu);

disp('下界 Weibull 参数估计 [a, b, c]：')
a_b_c_l = [al, bl, cl]

disp('下界最大对数似然值：')
lnL_l

disp('上界 Weibull 参数估计 [a, b, c]：')
a_b_c_u = [au, bu, cu]

disp('上界最大对数似然值：')
lnL_u

a_l = al;
b_l = bl;
c_l = cl;

a_u = au;
b_u = bu;
c_u = cu;

f = @(x,a,b,c) (b/a) .* ((x-c)./a).^(b-1) .* exp(-((x-c)./a).^b);

t_l = linspace(c_l, max(xl)*1.5, 500);
t_u = linspace(c_u, max(xu)*1.5, 500);

yy_l = f(t_l, a_l, b_l, c_l);
yy_u = f(t_u, a_u, b_u, c_u);

F_l = trapz(t_l, yy_l)
F_u = trapz(t_u, yy_u)

figure('name','wblthree')
plot(t_u, yy_u, 'r', 'LineWidth', 1.2)
hold on
plot(t_l, yy_l, 'b', 'LineWidth', 1.2)
plot(xu, zeros(size(xu)), '+r')
plot(xl, zeros(size(xl)), 'ob')
grid on

axis([min([t_l t_u]) max([t_l t_u]) 0 max([yy_l yy_u])*1.1])

xlabel('x')
ylabel('Probability density')
legend('upper bound Weibull PDF','lower bound Weibull PDF','upper samples','lower samples')

text(max(t_u)/4, max(yy_u)/2, ...
    ['upper: a = ' num2str(a_u,'%0.4f') ...
     ', b = ' num2str(b_u,'%0.4f') ...
     ', c = ' num2str(c_u,'%0.4f')], ...
     'fontsize',12,'color','r')

text(max(t_l)/4, max(yy_l)/3, ...
    ['lower: a = ' num2str(a_l,'%0.4f') ...
     ', b = ' num2str(b_l,'%0.4f') ...
     ', c = ' num2str(c_l,'%0.4f')], ...
     'fontsize',12,'color','b')

figure
wblplot(xl)
title('Lower bound Weibull probability plot')

figure
wblplot(xu)
title('Upper bound Weibull probability plot')

tt2 = (1:n)' * 15;

p_lower = exp(-((xl - c_l)./a_l).^b_l);
p_upper = exp(-((xu - c_u)./a_u).^b_u);

figure
plot(tt2, p_upper, '-+r')
hold on
plot(tt2, p_lower, '-ob')
grid on

xlabel('Time/(min)','Fontname','Times New Roman','Fontsize',14)
ylabel('Health degree/(%)','Fontname','Times New Roman','Fontsize',14)
legend('upper bound of health degree','lower bound of health degree')

fp_lower = (b_l/a_l) .* ((xl - c_l)./a_l).^(b_l-1) .* ...
           exp(-((xl - c_l)./a_l).^b_l);

fp_upper = (b_u/a_u) .* ((xu - c_u)./a_u).^(b_u-1) .* ...
           exp(-((xu - c_u)./a_u).^b_u);

figure
plot(tt2, fp_upper, '-+r')
hold on
plot(tt2, fp_lower, '-ob')
grid on

xlabel('Time/(min)','Fontname','Times New Roman','Fontsize',14)
ylabel('Probability density','Fontname','Times New Roman','Fontsize',14)
legend('upper bound PDF','lower bound PDF')

pdfmi_min = fp_lower;
pdfmi_max = fp_upper;