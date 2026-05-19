%% Calculate the utility value of the performance evaluation results of the habit formation group
clc 
clear all
close all

load outlo.mat
load outup.mat

dd=[0 40 80]';
N=240;
for i=1:N
    x0=[outlo(i,1) outlo(i,2) outup(i,3)];    
    lb=[outlo(i,1) outlo(i,2) outlo(i,3)];    
    ub=[outup(i,1) outup(i,2) outup(i,3)]; 
    A = []; 
    b = [];
    Aeq=[1 1 1];     
    beq=[1];
    funnf=@(x)[x(1),x(2),x(3)]*dd;
    [x,fval]=fmincon(funnf,x0,A,b,Aeq,beq,lb,ub);
    outmin(i)=fval;
end

 for i=1:N
    x0=[outup(i,1) outup(i,2) outlo(i,3)];   
    lb=[outlo(i,1) outlo(i,2) outlo(i,3)];   
    ub=[outup(i,1) outup(i,2) outup(i,3)]; 
    A = [];  
    b = [];
    Aeq=[1 1 1];     
    beq=[1];
    funnf2=@(x)-[x(1),x(2),x(3)]*dd;
    [x,fval]=fmincon(funnf2,x0,A,b,Aeq,beq,lb,ub);
    outmax(i)=-fval;
 end

 xx=randperm(240);
 t=sort(xx);
 tt=t*15;

 for i=1:240
     oo(i)=outmax(i)-outmin(i);
     utiout(i,1)=outmin(i);
     utiout(i,2)=oo(i);
 end
   
figure(1)

plot(tt,outmax,'-+b')
hold on
plot(tt,outmin,'-*r')
hold on
bar(tt,utiout,0.2,'stacked')
grid on
xlabel('Time/(min)','Fontname','Times New Roman','Fontsize',14)
ylabel('Navigation deviation/(m)','Fontname','Times New Roman','Fontsize',14)
legend('upper bound of navigation deviation','lower bound of navigation deviation')


for i=1:N
    hmin(i)=1-outmin(i)/150;
    hmax(i)=1-outmax(i)/150;
end

hmax';
hmin';
outmax'
outmin'
save outmax.mat outmax
save outmin.mat outmin

figure(2)
plot(tt,hmin,'-*g')
hold on
plot(tt,hmax,'-+k')
grid on
xlabel('Time/(min)','Fontname','Times New Roman','Fontsize',14)
ylabel('Health degree/%','Fontname','Times New Roman','Fontsize',14)
legend('upper bound of health degree','lower bound of health degree')
