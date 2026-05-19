%% This program performs the initial evaluation of the gyroscope.
% It imports input data, converts the input information,
% and then performs evidence fusion.

clc
clear all
close all

load kkk0.mat
load kkk1.mat
load kkk00.mat
load kkk11.mat
load w2min.mat
load w2max.mat
load w3min.mat
load w3max.mat

d0=kkk0';
d1=kkk1';
d00=kkk00';
d11=kkk11';

%% Convert input information into belief degrees

Z=[0,0.04,0.08];       % Reference values of K0
P=[0,0.025,0.060];     % Reference values of K1
N=240;

beta1=zeros(N,3);      % Belief degree beta: convert K0 into belief degrees
beta2=zeros(N,3);

for i=1:N
    if d0(i)>=Z(2) && d00(i)<=Z(3)
        beta1(i,3)=(d0(i)-Z(2))/(Z(3)-Z(2));
        beta2(i,3)=(d00(i)-Z(2))/(Z(3)-Z(2));
        beta1(i,2)=(Z(3)-d00(i))/(Z(3)-Z(2));
        beta2(i,2)=(Z(3)-d0(i))/(Z(3)-Z(2));
        beta1(i,1)=0;
        beta2(i,1)=0;
    elseif d0(i)>=Z(1) && d0(i)<=Z(2) && d00(i)>=Z(2) && d00(i)<=Z(3)
        beta1(i,1)=0;
        beta2(i,1)=(Z(2)-d0(i))/(Z(2)-Z(1));
        beta1(i,2)=min((Z(3)-d00(i))/(Z(3)-Z(2)),(d0(i)-Z(1))/(Z(2)-Z(1)));
        beta2(i,2)=1;
        beta1(i,3)=0;
        beta2(i,3)=(d00(i)-Z(2))/(Z(3)-Z(2));
    elseif d0(i)>=Z(1) && d00(i)<=Z(2)
        beta1(i,3)=0;
        beta2(i,3)=0;
        beta1(i,2)=(d0(i)-Z(1))/(Z(2)-Z(1));
        beta2(i,2)=(d00(i)-Z(1))/(Z(2)-Z(1));
        beta1(i,1)=(Z(2)-d00(i))/(Z(2)-Z(1));
        beta2(i,1)=(Z(2)-d0(i))/(Z(2)-Z(1));
    end
end 

beta3=zeros(N,3);      % Belief degree beta: convert K1 into belief degrees, representing the lower bound
beta4=zeros(N,3);      % Belief degree beta: representing the upper bound

for i=1:N
    if d1(i)>=P(2) && d11(i)<=P(3)
        beta3(i,3)=(P(2)-d1(i))/(P(2)-P(3));
        beta4(i,3)=(P(2)-d11(i))/(P(2)-P(3));
        beta3(i,2)=(d11(i)-P(3))/(P(2)-P(3));
        beta4(i,2)=(d1(i)-P(3))/(P(2)-P(3));
        beta3(i,1)=0;
        beta4(i,1)=0;
    elseif d1(i)>=P(1) && d1(i)<=P(2) && d11(i)>=P(2) && d11(i)<=P(3)
        beta3(i,1)=0;
        beta4(i,1)=(d1(i)-P(2))/(P(1)-P(2));
        beta3(i,2)=min((d11(i)-P(3))/(P(2)-P(3)),(P(1)-d1(i))/(P(1)-P(2)));
        beta4(i,2)=1;
        beta3(i,3)=0;
        beta4(i,3)=(P(2)-d11(i))/(P(2)-P(3));
    elseif d1(i)>=P(1) && d11(i)<=P(2)
        beta3(i,3)=0; 
        beta4(i,3)=0;
        beta3(i,2)=(P(1)-d1(i))/(P(1)-P(2));
        beta4(i,2)=(P(1)-d11(i))/(P(1)-P(2));
        beta3(i,1)=(d11(i)-P(2))/(P(1)-P(2));
        beta4(i,1)=(d1(i)-P(2))/(P(1)-P(2));
    end
end

for i=1:240
   beta5(i,2)=beta2(i,1)-beta1(i,1);
   beta5(i,1)=beta1(i,1);

   beta6(i,2)=beta2(i,2)-beta1(i,2);
   beta6(i,1)=beta1(i,2);

   beta7(i,2)=beta2(i,3)-beta1(i,3);
   beta7(i,1)=beta1(i,3);

   beta8(i,2)=beta4(i,1)-beta3(i,1);
   beta8(i,1)=beta3(i,1);

   beta9(i,2)=beta4(i,2)-beta3(i,2);
   beta9(i,1)=beta3(i,2);

   beta10(i,2)=beta4(i,3)-beta3(i,3);
   beta10(i,1)=beta3(i,3);
end

figure(1)    % Bar chart of belief degrees after input transformation for K0
subplot(3,1,1)
plot(beta1(:,1),'-.b')
hold on
plot(beta2(:,1),'-.r')
hold on
bar(beta5,0.3,'stacked')
xlabel('Number','Fontname','Times New Roman','Fontsize',10)
ylabel('Belief Degree of GOOD','Fontname','Times New Roman','Fontsize',10)
grid on

subplot(3,1,2)
plot(beta1(:,2),'-.b')
hold on
plot(beta2(:,2),'-.r')
hold on
bar(beta6,0.3,'stacked')
xlabel('Number','Fontname','Times New Roman','Fontsize',10)
ylabel('Belief Degree of AVERAGE','Fontname','Times New Roman','Fontsize',10)
grid on

subplot(3,1,3)
plot(beta1(:,3),'-.b')
hold on
plot(beta2(:,3),'-.r')
hold on
bar(beta7,0.3,'stacked')
xlabel('Number','Fontname','Times New Roman','Fontsize',10)
ylabel('Belief Degree of POOR','Fontname','Times New Roman','Fontsize',10)
grid on
legend('lower bound of belief degree','upper bound of belief degree')

figure(2)    % Bar chart of belief degrees after input transformation for K1
subplot(3,1,1)
plot(beta3(:,1),'-.b')
hold on
plot(beta4(:,1),'-.r')
hold on
bar(beta8,0.3,'stacked')
xlabel('Number','Fontname','Times New Roman','Fontsize',10)
ylabel('Belief Degree of GOOD','Fontname','Times New Roman','Fontsize',10)
grid on

subplot(3,1,2)
plot(beta3(:,2),'-.b')
hold on
plot(beta4(:,2),'-.r')
hold on
bar(beta9,0.3,'stacked')
xlabel('Number','Fontname','Times New Roman','Fontsize',10)
ylabel('Belief Degree of AVERAGR','Fontname','Times New Roman','Fontsize',10)
grid on

subplot(3,1,3)
plot(beta3(:,3),'-.b')
hold on
plot(beta4(:,3),'-.r')
hold on
bar(beta10,0.3,'stacked')
xlabel('Number','Fontname','Times New Roman','Fontsize',10)
ylabel('Belief Degree of POOR','Fontname','Times New Roman','Fontsize',10)
grid on
legend('lower bound of belief degree','upper bound of belief degree')


%% IER fusion
w1lo=w3min;    % Lower and upper bounds of weights; w1 is the weight of K0
w1up=w3max;
w2lo=w2min;
w2up=w2max;

r1lo=0.7210;   % Lower and upper bounds of reliability
r1up=0.8000;
r2lo=0.8170;
r2up=0.8670;

for i=1:N
  
    x0=[beta1(i,1) beta1(i,2) beta2(i,3) beta3(i,1) beta3(i,2) beta4(i,3) w1lo(i) w2up(i) r1lo r2up];    
    % Initial values of parameters: ww1, ww2, r1, and r2

    lb=[beta1(i,1) beta1(i,2) beta1(i,3) beta3(i,1) beta3(i,2) beta3(i,3) w1lo(i) w2lo(i) r1lo r2lo];    
    % Constraint form 1: lower and upper bounds; use [] if not needed

    ub=[beta2(i,1) beta2(i,2) beta2(i,3) beta4(i,1) beta4(i,2) beta4(i,3) w1up(i) w2up(i) r1up r2up]; 

    A = [];  
    % Constraint form 2: linear inequality constraints; use [] if not needed

    b = [];

    Aeq=[1 1 1 0 0 0 0 0 0 0;
         0 0 0 1 1 1 0 0 0 0;
         0 0 0 0 0 0 1 1 0 0];     
    % Constraint form 3: linear equality constraints; use [] if not needed

    beq=[1;1;1];
    
    [x,fval]=fmincon(@funfin1,x0,A,b,Aeq,beq,lb,ub)
    outlo(i,1)=fval;
    
    [x,fval]=fmincon(@funfin2,x0,A,b,Aeq,beq,lb,ub);
    outlo(i,2)=fval;
    
    [x,fval]=fmincon(@funfin3,x0,A,b,Aeq,beq,lb,ub);
    outlo(i,3)=fval;
    
    [x,fval]=fmincon(@funfin4,x0,A,b,Aeq,beq,lb,ub);
    outup(i,1)=-fval;
    
    [x,fval]=fmincon(@funfin5,x0,A,b,Aeq,beq,lb,ub);
    outup(i,2)=-fval;
    
    [x,fval]=fmincon(@funfin6,x0,A,b,Aeq,beq,lb,ub);
    outup(i,3)=-fval;

end

save outlo.mat outlo
save outup.mat outup

for i=1:240
   tem1(i,2)=outup(i,1)-outlo(i,1);
   tem1(i,1)=outlo(i,1);

   tem2(i,2)=outup(i,2)-outlo(i,2);
   tem2(i,1)=outlo(i,2);

   tem3(i,2)=outup(i,3)-outlo(i,3);
   tem3(i,1)=outlo(i,3);
end

figure(3)    % Plot the bar chart of belief degrees for the evaluation results
subplot(3,1,1)
plot(outlo(:,1),'-.b')
hold on
plot(outup(:,1),'-.r')
hold on
bar(tem1,0.3,'stacked')
xlabel('Number','Fontname','Times New Roman','Fontsize',11)
ylabel('Belief Degree of GOOD','Fontname','Times New Roman','Fontsize',10)
grid on

subplot(3,1,2)
plot(outlo(:,2),'-.b')
hold on
plot(outup(:,2),'-.r')
hold on
bar(tem2,0.3,'stacked')
xlabel('Number','Fontname','Times New Roman','Fontsize',11)
ylabel('Belief Degree of AVERAGR','Fontname','Times New Roman','Fontsize',10)
grid on

subplot(3,1,3)
plot(outlo(:,3),'-.b')
hold on
plot(outup(:,3),'-.r')
hold on
bar(tem3,0.3,'stacked')
xlabel('Number','Fontname','Times New Roman','Fontsize',11)
ylabel('Belief Degree of POOR','Fontname','Times New Roman','Fontsize',10)
grid on
legend('lower bound of belief degree','upper bound of belief degree')