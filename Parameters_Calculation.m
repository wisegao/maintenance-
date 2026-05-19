%% IER parameter calculation
clc
clear all
close all

load kkk0.mat
load kkk1.mat
load kkk00.mat
load kkk11.mat
N=240;

% First, calculate the reliability

rl=0.002;   % Set the lower threshold for reliable vibration data
ru=0.0642;  % Set the upper threshold for reliable vibration data
xl=kkk0;    % Interval data of the indicator: lower bound
xu=kkk00;   % Interval data of the indicator: upper bound

% Calculate the reliability of interval vibration data
M=10000;    % Set the number of Monte Carlo simulations
for j=1:M   
        k=0;     % Initialize k, m1, and n to zero
        m1=0;
        n=0;
    for i=1:N     % Sample randomly within the interval data range
        zhx(i)=xu(i)-xl(i); 
        xrd(i)=rand(1)*zhx(i)+xl(i);  
        if xrd(i)>=rl && xrd(i)<=ru
            k=k+1;
        elseif xrd(i)<=rl
            m1=m1+1;
        elseif xrd(i)>=ru
            n=n+1;
        end
    end
     r1mc(j)=(k)/N;
end
r1_max=max(r1mc,[],'all')   % k0
r1_min=min(r1mc,[],'all')   % k0


tu=0.043;   % Set the upper threshold for reliable monitoring data
tl=0.002;   % Set the lower threshold for reliable monitoring data
ml=kkk1;    % Interval data of the indicator: lower bound
mu=kkk11;   % Interval data of the indicator: upper bound

% Calculate the reliability of interval temperature data
M=10000;    % Set the number of Monte Carlo simulations
for j=1:M   
        k=0;     % Initialize k, m1, and n to zero
        m1=0;
        n=0;
    for i=1:N     % Sample randomly within the interval data range
        mx(i)=mu(i)-ml(i); 
        trd(i)=rand(1)*mx(i)+ml(i);  
        % if xrd(i)>=tl && trd(i)<=tu
        if trd(i)>=tl && trd(i)<=tu
            k=k+1;
        elseif trd(i)<=tl
            m1=m1+1;
        elseif trd(i)>=tu
            n=n+1;
        end
     end
     r2mc(j)=(k)/N;
end
r2_max=max(r2mc,[],'all')   % k1
r2_min=min(r2mc,[],'all')   % k1


%% Calculate the weights of vibration and temperature
zh2=kkk00;
zh1=kkk0;

zuu=kkk11;
zul=kkk1;

for j=1:10000   % Perform 10,000 Monte Carlo sampling simulations
    for i=1:N     
         h1=zh2(i)-zh1(i);     
         % h1 is an intermediate variable representing the interval range
         % Randomly sample from the K0 interval
         y(i)=rand(1,1)*h1+zh1(i);  

         h2=zuu(i)-zul(i);     
         % h2 is an intermediate variable representing the interval range of K1
         yh(i)=rand(1,1)*h2+zul(i);  
    end

    r3=y';    % k0
    r4=yh';   % k1

    for k=1:N
        yw1=r4(1:k);    % k1
        zw1=r3(1:k);    % k0

        yw1a(k)=sum(yw1)/k;   % k1
        zw1a(k)=sum(zw1)/k;

        for i=1:k
            BB(i)=(r4(i)-yw1a(k))^2;    % k1
            C(i)=(r3(i)-zw1a(k))^2;     % k0
        end

        syw(k)=sqrt(sum(BB)/(k-1));    % k1
        szw(k)=sqrt(sum(C)/(k-1));     % k0

        vyw(k)=syw(k)/yw1a(k);         % k1
        vzw(k)=szw(k)/zw1a(k);

        w2(k,j)=vyw(k)/(vyw(k)+vzw(k));     % k1
        w3(k,j)=vzw(k)/(vyw(k)+vzw(k));     % k0
    end
end

w2max=max(w2,[],2);     % Calculate the maximum value of each row in w2
w3max=max(w3,[],2);     

w2min=min(w2,[],2);     % Calculate the minimum value of each row in w2
w3min=min(w3,[],2);

w2max(1)=1/2;           % The first upper and lower weight values are NaN, which are not allowed in subsequent applications
w3max(1)=1/2;

w2min(1)=1/2;           % k1
w3min(1)=1/2;           % k0

w2min;
w2max;

w3min;
w3max;

for i=1:240
    w_ba1(i,1)=w2min(i);
    w_ba1(i,2)=w2max(i)-w2min(i);

    w_ba2(i,1)=w3min(i);
    w_ba2(i,2)=w3max(i)-w3min(i);
end


figure(1)           % Plot the bar chart of weights
subplot(2,1,2)  
plot(w2max,'-+b')
hold on
plot(w2min,'-+k')
hold on
bar(w_ba1,0.6,'stacked')     % k1
grid on
xlabel('Sample Number','Fontname','Times New Roman','Fontsize',12)
ylabel('Weight of the First-Order Coefficient Indicator','Fontname','Times New Roman','Fontsize',12)
legend('Upper Bound of Weight Range','Lower Bound of Weight Range','Location','Best')
% axis([0,90,0,1])

subplot(2,1,1)
plot(w3max,'-+r')
hold on
plot(w3min,'-+y')
hold on
bar(w_ba2,0.6,'stacked')    % k0
grid on
xlabel('Sample Number','Fontname','Times New Roman','Fontsize',12)
ylabel('Weight of the Constant-Term Coefficient Indicator','Fontname','Times New Roman','Fontsize',12)
% axis([0,90,0,1])
legend('Upper Bound of Weight Range','Lower Bound of Weight Range','Location','Best')

save w2min.mat w2min
save w2max.mat w2max
save w3min.mat w3min
save w3max.mat w3max