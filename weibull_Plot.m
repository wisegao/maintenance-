%% Plot interval PDF of Weibull distribution
clc
clear all
close all

al=42.3417;
bl=1.4687;
cl=-0.2746;

am=46.8058;
bm=1.7108;
cm=0;

load outmax.mat
load outmin.mat

x=outmax;
y=outmin;
for i=1:6
    a(i)=rand(1)*(am-al)+al;
    b(i)=rand(1)*(bm-bl)+bl;
    c(i)=rand(1)*(cm-cl)+cl;
end


%% PDF
for i=1:240
    for j=1:6
    p(j,i)=(b(j)/a(j))*(x(i)-c(j))^(b(j)-1)*exp(-(x(i)/a(j)-c(j)/a(j))^b(j)); 
    end
end



for i=1:240
    p1(i)=(bl/al)*(x(i)-cl)^(bl-1)*exp(-(x(i)/42.3417+0.2746/42.3417)^1.4687);  % Minimum value

end

for i=1:240
    p2(i)=(bm/am)*(x(i)-cm)^(bm-1)*exp(-(x(i)/46.8058)^1.7108);  % Maximum value

end


 xx=randperm(240);
 t2=sort(xx);
 tt2=t2*15;

figure(6)
plot(tt2,p2,'-+r')  % Lower bound
hold on
plot(tt2,p1,'-ob')  % Upper bound
hold on
plot(tt2,p(1,:),'-sy')
hold on
plot(tt2,p(2,:),'-Pg')
hold on
plot(tt2,p(3,:),'--m')
hold on
plot(tt2,p(4,:),'-^k')
hold on
plot(tt2,p(5,:),'-dc')
hold on
plot(tt2,p(6,:),'-*k')
grid on
xlabel('Time/(min)','Fontname','Times New Roman','Fontsize',14)
ylabel('Probability density','Fontname','Times New Roman','Fontsize',14)
legend('upper bound of healty degree','lower bound of health degree')




for i=1:240
    for j=1:6
    pp(j,i)=(b(j)/a(j))*(y(i)-c(j))^(b(j)-1)*exp(-(y(i)/a(j)-c(j)/a(j))^b(j)); 
    end
end



for i=1:240
    pp1(i)=(bl/al)*(y(i)-cl)^(bl-1)*exp(-(y(i)/42.3417+0.2746/42.3417)^1.4687);  % Minimum value

end

for i=1:240
    pp2(i)=(bm/am)*(y(i)-cm)^(bm-1)*exp(-(y(i)/46.8058)^1.7108);  % Maximum value

end

figure(7)
plot(tt2,pp2,'-+r')  % Lower bound
hold on
plot(tt2,pp1,'-ob')  % Upper bound
hold on
plot(tt2,pp(1,:),'-sy')
hold on
plot(tt2,pp(2,:),'-Pg')
hold on
plot(tt2,pp(3,:),'--m')
hold on
plot(tt2,pp(4,:),'-^k')
hold on
plot(tt2,pp(5,:),'-dc')
hold on
plot(tt2,pp(6,:),'-*k')
grid on
xlabel('Time/(min)','Fontname','Times New Roman','Fontsize',14)
ylabel('Probability density','Fontname','Times New Roman','Fontsize',14)
legend('upper bound of healty degree','lower bound of health degree')

for i=1:240
    xx1(i)=tt2(i);
    xx1(481-i)=tt2(i);
    yy1(i)=pp1(i);
    yy1(481-i)=p2(i);
end

for i=1:240
    tel(i)=p2(i)-pp1(i);
    pd(i,1)=pp1(i);
    pd(i,2)=tel(i);
end

figure(8)
% plot(tt2,pp2,'-+r')  % Lower bound data
% hold on
plot(tt2,p2,'-+g')  % Lower bound
hold on
plot(tt2,pp1,'-ob')  % Upper bound
hold on
bar(tt2,pd,0.2,'stacked')
% patch(xx1,yy1,'red')
% plot(tt2,p1,'-og')  % Upper bound
grid on
xlabel('Time/(min)','Fontname','Times New Roman','Fontsize',14)
ylabel('Probability density','Fontname','Times New Roman','Fontsize',14)
legend('upper bound of healty degree','lower bound of health degree')


%% Plot health degree curve

for i=1:240
    he1x(i)=exp(-(x(i)/42.3417+0.2746/42.3417)^1.4687);  % Minimum value
    he2y(i)=exp(-(y(i)/46.8058)^1.7108);  % Maximum value
end


for i=1:240
    xx(i)=tt2(i);
    xx(481-i)=tt2(i);
    yy(i)=he1x(i);
    yy(481-i)=he2y(i);
end


for i=1:240 
    te(i)=he2y(i)-he1x(i);
    re(i,1)=he1x(i);
    re(i,2)=te(i);
end


figure(9)
plot(tt2,he2y,'-og')  % Upper bound
hold on
plot(tt2,he1x,'-+r')  % Lower bound data
hold on
bar(tt2,re,0.2,'stacked')

grid on
xlabel('Time/(min)','Fontname','Times New Roman','Fontsize',14)
ylabel('Health degree','Fontname','Times New Roman','Fontsize',14)
legend('upper bound of healty degree','lower bound of health degree')