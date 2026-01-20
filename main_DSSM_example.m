%% Example code for the DSSM method.

% Code for Example 3.
% Developed by E. Goicoechea, J. Ballaben, F. Buezas
% Date: 19/JAN/2026

%% Run MCMC after DSSM?

runMCMC=true;

%% Generate input parameters (sweeping CDF domain)

% -- Define input distribution to use
DSSM.inputDistribution=DefineDistribution();

% -- Prepare domain samples (partition)

% -- Temporary inspection points vector

% -- Number divisions (in partition)
DSSM.N=100;

% -- Number of divisions of previous run. If prevN is different that N
% then the simulation must be rerun. Note that in a more optimise code one
% could just add extra point to the simulation and just run for those new points.
if ~isfield(DSSM,"prevN")
    DSSM.prevN=0;
end

% If number of divisions is changed

DSSM.x_values_temp = (0:1/(DSSM.N-1):1);

% Compute distribution's mean;

% Fixing center so that the support does not change between simulations
DSSM.centeredAt = 0.5;


% -- Initialise input discretisation vector
DSSM.x=zeros(1,numel(DSSM.x_values_temp)-1); %
DSSM.xp=zeros(1,numel(DSSM.x_values_temp)-1); %

% -- Define local concentration position within each partition interval
% a=0 means concentrate to the left of the interval, a=1 means to the
% right. Between 0 and 1 places the point within the interval
DSSM.a=1.0;

%% Process input parameter probabilities

% -- Compute CDF values
p = cdf(DSSM.inputDistribution, DSSM.x_values_temp);


% Slicing to allow using parfor
local_x =DSSM.x;
local_x_values_temp = DSSM.x_values_temp;
local_a = DSSM.a;

parfor i=1:(numel(local_x_values_temp)-1)
    local_x(i)=local_x_values_temp(i+1) + (local_a)*(local_x_values_temp(i+1)-local_x_values_temp(i+1));
    local_xp(i)=p(i+1)-p(i);
end

% Store the computed local_x and local_xp values in the DSSM structure
% Apply a scale so that x does not go from [0 1] but from [0 1]*scale
DSSM.xscale=1/100;
DSSM.centeredAt=DSSM.centeredAt*DSSM.xscale;
DSSM.x = local_x*DSSM.xscale;
DSSM.xp = local_xp;

%%

% Define time integration span
tspan=[0 500];

% Define initial conditions (healthy first, infected second).
y0=[100,200];

% b = infection rate (1-protection rate)
b=0.001;
% c = imigration rate of infected individuals
c=0.0001;
% d = death rate
d=0.02;
% e = cure rate
e = 1;
%e = 0.008;
% K = inverse of the carrying capacity - logistic growth. Defines the maximum population
% size that the enivornment can sustain for species y1 in the absense of a
% second species. In the context of illness, even without infection the
% healthy population cannot grow indifinetly. It is contrasined by K.
% Carrying Capacity (The "ceiling" for the healthy population).
K=1/30000;
K=0; %if set to zero disables logistic growth term.

%% Transform random input (through physical/mathematical model)


NSims=DSSM.N-1;

if DSSM.prevN~=DSSM.N
    t_selected = zeros(NSims,1);
    y_selected = zeros(NSims,2);
    DSSM.prevN=DSSM.N;
    parfor i=1:NSims


        % a = immigration rate of healthy individuals
        a=0.012+DSSM.x(i)-DSSM.centeredAt;


        [t_all,y_all]=RunModel(a,b,c,d,e,K,tspan,y0);

        fplot=false
        if fplot==true && rem(i,10)==0
            figure(1000)
           
            plot(t_all, y_all, 'LineWidth', 1.5)
            hold on
            % yline(0, '--r', 'Extinction Threshold')
            legend('y(1) healthy pop', 'y(2) infected pop')
            grid on
            subplot(2,1,1)
            plot(y_all(2000:end,1), y_all(2000:end,2), 'LineWidth', 1.5)
            drawnow()
        end

        t_selected(i)=t_all(end);
        y_selected(i,:)=y_all(end,:);
        p_output(i) =  local_xp(i);
    end

end

%% Process selected y1
y1 = (y_selected(:,1));


% C: unique values, ia: index of first occurrence, ic: index mapping
[C, ia, ic] = unique(y1);

% Group the original indices by their value identity
indices = accumarray(ic, (1:numel(y1))', [], @(x) {x});

% To see indices for the value '10' (which is C(1)):
y1=C;
for i=1:numel(y1)
    y1p(i)=sum(local_xp(indices{i}));
end


%% Process selected y2
y2 = (y_selected(:,2));


% C: unique values, ia: index of first occurrence, ic: index mapping
[C, ia, ic] = unique(y2);

% Group the original indices by their value identity
indices = accumarray(ic, (1:numel(y2))', [], @(x) {x});

% To see indices for the value '10' (which is C(1)):
y2=C;
for i=1:numel(y2)
    y2p(i)=sum(local_xp(indices{i}));
end

% subplot(2,2,4)
bandwidth1=5;
hold on
[y1ks, xi1] = ksdensity(y1, 'Weights', y1p,'Bandwidth',bandwidth1);
[y2ks, xi2] = ksdensity(y2, 'Weights', y2p,'Bandwidth',bandwidth1);

plot(xi1, y1ks, 'LineWidth', 2,'Color','b');
plot(xi2, y2ks, 'LineWidth', 2,'Color','r');
xlim([300 1200])
ylim([0 0.09])


%% Run MCMC simulation
if runMCMC==true
    MCMC_N_Sims=100;
    t_selected_MCMC = zeros(MCMC_N_Sims,1);
    y_selected_MCMC = zeros(MCMC_N_Sims,2);
    parfor i=1:MCMC_N_Sims
        a=0.012+random(DSSM.inputDistribution,1)*DSSM.xscale-DSSM.centeredAt;
        [t_all,y_all]=RunModel(a,b,c,d,e,K,tspan,y0);
        t_selected_MCMC(i)=t_all(end);
        y_selected_MCMC(i,:)=y_all(end,:);
    end

    [y1ks, xi1] = ksdensity(y_selected_MCMC(:,1), 'Bandwidth',bandwidth1);
    [y2ks, xi2] = ksdensity(y_selected_MCMC(:,2), 'Bandwidth',bandwidth1);
    plot(xi1, y1ks, 'LineWidth', 2,'Color','k','LineStyle','--');
    plot(xi2, y2ks, 'LineWidth', 2,'Color','k','LineStyle','--');

end

