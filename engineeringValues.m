%%==========================================================
% Engineering Quantities for All Governing Parameters
% Skin Friction, Nusselt Number and Sherwood Number
%%==========================================================

clc
clear

%% Fixed Parameters

Re    = 10;
Ha    = 2;
Pr    = 7;
Sc    = 5;
Ec    = 0.2;
Nb    = 0.2;
Nt    = 0.2;
Kr    = 0.1;
beta  = 1.0;

mu_f  = 1;
k_f   = 1;

Nr = 150;
R  = 1;
dr = R/Nr;

%% Parameter values

Ha_values    = [0 1 2 3 4];
Ec_values    = [0 0.2 0.4 0.6];
Kr_values    = [0 0.1 0.2 0.3];
Nb_values    = [0.1 0.3 0.5 0.7];
Nt_values    = [0.1 0.3 0.5 0.7];
Pr_values    = [3 5 7 10];
Beta_values  = [0.5 1 2 5];

%%==========================================================
% HARTMANN NUMBER
%%==========================================================

Result_Ha = [];

for i=1:length(Ha_values)

    Ha = Ha_values(i);

    %-----------------------------------------
    % CALL YOUR SOLVER HERE
    %-----------------------------------------
    %
    % Replace the next line with your solver
    %
    [u,theta,phi,mu_eff,k_hnf] = Solver(...
        Re,Ha,Pr,Sc,Ec,Nb,Nt,Kr,beta);
    %
    %-----------------------------------------

    Cf = (mu_eff/mu_f)*(u(end)-u(end-1))/dr;

    Nu = -(k_hnf/k_f)*(theta(end)-theta(end-1))/dr;

    Sh = -(phi(end)-phi(end-1))/dr;

    Result_Ha=[Result_Ha;
        Ha Cf Nu Sh];

end

%%==========================================================
% ECKERT NUMBER
%%==========================================================

Result_Ec=[];

for i=1:length(Ec_values)

    Ec=Ec_values(i);

    [u,theta,phi,mu_eff,k_hnf] = Solver(...
        Re,Ha,Pr,Sc,Ec,Nb,Nt,Kr,beta);

    Cf=(mu_eff/mu_f)*(u(end)-u(end-1))/dr;

    Nu=-(k_hnf/k_f)*(theta(end)-theta(end-1))/dr;

    Sh=-(phi(end)-phi(end-1))/dr;

    Result_Ec=[Result_Ec;
        Ec Cf Nu Sh];

end

%%==========================================================
% CHEMICAL REACTION
%%==========================================================

Result_Kr=[];

for i=1:length(Kr_values)

    Kr=Kr_values(i);

    [u,theta,phi,mu_eff,k_hnf]=Solver(...
        Re,Ha,Pr,Sc,Ec,Nb,Nt,Kr,beta);

    Cf=(mu_eff/mu_f)*(u(end)-u(end-1))/dr;

    Nu=-(k_hnf/k_f)*(theta(end)-theta(end-1))/dr;

    Sh=-(phi(end)-phi(end-1))/dr;

    Result_Kr=[Result_Kr;
        Kr Cf Nu Sh];

end

%%==========================================================
% BROWNIAN MOTION
%%==========================================================

Result_Nb=[];

for i=1:length(Nb_values)

    Nb=Nb_values(i);

    [u,theta,phi,mu_eff,k_hnf]=Solver(...
        Re,Ha,Pr,Sc,Ec,Nb,Nt,Kr,beta);

    Cf=(mu_eff/mu_f)*(u(end)-u(end-1))/dr;

    Nu=-(k_hnf/k_f)*(theta(end)-theta(end-1))/dr;

    Sh=-(phi(end)-phi(end-1))/dr;

    Result_Nb=[Result_Nb;
        Nb Cf Nu Sh];

end

%%==========================================================
% THERMOPHORESIS
%%==========================================================

Result_Nt=[];

for i=1:length(Nt_values)

    Nt=Nt_values(i);

    [u,theta,phi,mu_eff,k_hnf]=Solver(...
        Re,Ha,Pr,Sc,Ec,Nb,Nt,Kr,beta);

    Cf=(mu_eff/mu_f)*(u(end)-u(end-1))/dr;

    Nu=-(k_hnf/k_f)*(theta(end)-theta(end-1))/dr;

    Sh=-(phi(end)-phi(end-1))/dr;

    Result_Nt=[Result_Nt;
        Nt Cf Nu Sh];

end

%%==========================================================
% PRANDTL NUMBER
%%==========================================================

Result_Pr=[];

for i=1:length(Pr_values)

    Pr=Pr_values(i);

    [u,theta,phi,mu_eff,k_hnf]=Solver(...
        Re,Ha,Pr,Sc,Ec,Nb,Nt,Kr,beta);

    Cf=(mu_eff/mu_f)*(u(end)-u(end-1))/dr;

    Nu=-(k_hnf/k_f)*(theta(end)-theta(end-1))/dr;

    Sh=-(phi(end)-phi(end-1))/dr;

    Result_Pr=[Result_Pr;
        Pr Cf Nu Sh];

end

%%==========================================================
% CASSON PARAMETER
%%==========================================================

Result_Beta=[];

for i=1:length(Beta_values)

    beta=Beta_values(i);

    [u,theta,phi,mu_eff,k_hnf]=Solver(...
        Re,Ha,Pr,Sc,Ec,Nb,Nt,Kr,beta);

    Cf=(mu_eff/mu_f)*(u(end)-u(end-1))/dr;

    Nu=-(k_hnf/k_f)*(theta(end)-theta(end-1))/dr;

    Sh=-(phi(end)-phi(end-1))/dr;

    Result_Beta=[Result_Beta;
        beta Cf Nu Sh];

end

%%==========================================================
% DISPLAY RESULTS
%%==========================================================

disp('Hartmann Number')
disp(array2table(Result_Ha,...
'VariableNames',{'Ha','Cf','Nu','Sh'}))

disp('Eckert Number')
disp(array2table(Result_Ec,...
'VariableNames',{'Ec','Cf','Nu','Sh'}))

disp('Chemical Reaction')
disp(array2table(Result_Kr,...
'VariableNames',{'Kr','Cf','Nu','Sh'}))

disp('Brownian Motion')
disp(array2table(Result_Nb,...
'VariableNames',{'Nb','Cf','Nu','Sh'}))

disp('Thermophoresis')
disp(array2table(Result_Nt,...
'VariableNames',{'Nt','Cf','Nu','Sh'}))

disp('Prandtl Number')
disp(array2table(Result_Pr,...
'VariableNames',{'Pr','Cf','Nu','Sh'}))

disp('Casson Parameter')
disp(array2table(Result_Beta,...
'VariableNames',{'Beta','Cf','Nu','Sh'}))