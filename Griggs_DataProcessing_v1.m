%% Calculation for experiments using the Griggs rig at Hiroshima University
% Written by Keishi Okazaki @ Hiroshima University, 11/09/2023.
% Original version of this script was used in Okazaki & Hirth, 2016 & 2019, and Okazaki et al., 2021.

%published under CC licence 4.0
%free to share and modify as long as source is cited.
%https://creativecommons.org/licenses/by/4.0/

%% Sample geometry etc.
Sl = 12.25; %Sample length for axial compression, mm
Sd = 6.00; %Sample diameter, mm
Pd = 6.35; %Sigma1 piston diameter, mm
Th0 = 1.0; %Initial sample gouge/wafer thickness for general shear, mm 1.097 for lawsonite
Thf = 0.95; %Final sample gouge/wafer thickness for general shear measured from the thin section, mm 0.997
uB = 0; %Boundary slip between the sample and shear pistons measured from the thin section, mm
Theta = 45; %Precut angle, Degree

P_shift = 0; % pressure correction from the load cycle
P_factor = 0.955; %Pc factor from the friction of sigma3 piston estimated from the load cycle

% f = 1; % Sampling rate [Hz]
% Adr = 0.000183; %10^-5 gear, Axial displacement rate, mm/s
% Adr = 0.0000183; %10^-6 gear
Sa = Sd^2*pi/4; % Sample area, mm^2
Psa = Sd^2*pi/4/sin(Theta/180*pi); % Shear area, mm^2
Sap = Pd^2*pi/4; % Sigma1 piston area, mm^2
Stff =100.48/Sa*1000; %Machine static stiffness in MPa/mm.
% k = 118kN/mm for Brown rigs, 35.6 kN/mm with spring for Brown rig, 100.48 for the Jamstec rig

c = 1; % count for fitting

%% hitpointcal_disp_JAM_v2
% import a file
fileimport = 'on'; % 'on' or 'off'

switch fileimport
    case 'on'
        clear l1 l2
        clc
        ori = []; % Make an empty matrix
        t = [];
        openfile = uigetfile('.CSV', 'Select files','MultiSelect','off')
        [mm,nn] = size(openfile);
        ori = dlmread(char(openfile),',',14,0);
    case 'off'
end

%% Making dataset
% const0 = [25 100;800 10000]; %Initial values for LSF. You can change this value for each rig.
const0 = [20 0;1000 1000]; % for indium
%const0 = [20 1000;200 -2000]; %Initial values for Rig III?
% const0 = [57,-6;417,-446]

Lm = length(ori(:,1));

dataset = [ori(:,1) ori(:,9) ori(:,4) ori(:,5) ori(:,3)]; % time, disp, s1, s3, T

Disp = dataset(:,2);

%% Calclation
FrictionCorrection = menu('How to correct the baseline?','Linear fricition','Constant friction');
PressureSelect = menu('Pressure','Data','Constant pressure');

switch PressureSelect
    case {1} % use raw data
        Pressure = dataset(:,4);

    case {2} % use constant pressure
        Pressure = str2double(inputdlg('Pressure [MPa]'));

    otherwise
        error('Select pressure')

end

fig = figure;
fig.Name = 'Make variables l1 and l2, then close the figure';
plot(Disp, dataset(:,3)-Pressure);
xlabel('loadpoint disp [mm]');
ylabel('Sigma1-Sigma3 [MPa]');

pause;

close all

while c ~= 0
    %% Fitting
    lines = [l1;l2]; % You MUST have two lines named "l1" and "l2" from your original data.
    A = zeros(2,2); % make an empty matrix
    [A B] = hitpointfit2(lines(:,1),lines(:,2),const0);
    %A:Fitted lines for the beseline and the elastic deformation of the sample
    %B:Displacement at the hit point

    x = Disp;
    y = dataset(:,3)-Pressure; %Sigma1-sigma3

    %%
    switch FrictionCorrection

        % Assume linear friction during a whole running, for low T experiments?
        case {1} %Linear fcition assuming
            yy = y - (A(1,1)*x+A(1,2)); % Mechanical data - base line
            baseline1 = A(1,1)*x+A(1,2); % Base line
            baseline2 = A(2,1)*x+A(2,2); % Slope of mechanical data
            C = (A(2,1).*x+A(2,2)) - (A(1,1).*x+A(1,2));
            yyy = yy;

            i = 1;
            while yyy(i) >= C(i)
                yyy(i) = C(i);
                i = i + 1;
            end

            for j=1:1:length(x)
                if yyy(j)<0
                    yyy(j) = 0;
                else
                    yyy(i) = yyy(i);
                end
            end

            % Assume constant friction after the hit point, maybe for high T experiment?
        case {2} %Constant friction assuming
            baseline1 = A(1,1)*x+A(1,2); % Base line
            baseline2 = A(2,1)*x+A(2,2); % Slope of mechanical data
            baseline1(baseline1>B(2)) = B(2); % Make a constant friction after the hit point
            yy = y - baseline1; % Mechanical data - base line
            C = baseline2 - baseline1;
            yyy = yy;

            i = 1;
            while yyy(i) >= C(i)
                yyy(i) = C(i);
                i = i + 1;
            end

            for j=1:1:length(x)
                if yyy(j)<0
                    yyy(j) = 0;
                else
                    yyy(i) = yyy(i);
                end
            end


        otherwise
            error('Error!! Select the assumption for the friction.')
    end


    %%
    f_fit = figure;
    plot(x,y,x,baseline1,x,baseline2,x,yy,x,C);
    hold on; plot(x,yyy,'-c','LineWidth',2);
    legend('raw data','base line1','base line2','data minused base line','the line used to solve hit point','final data');

    HitPoint_disp = B(1)
    Fitting_lines = A

    dataset2 = horzcat(dataset,yy,yyy); % Time, Load point disp, Load, Press, oC, Corrected load1, Corrected load2

    %%
    GoodBad = menu('Does the fitting result look ok?','Yes','No, try again.');

    switch GoodBad
        case {1} % yes
            c = 0;

        case {2} % No try again
            close all
            FitParaSet = menu('Initial values for the fitting','Please find them','I will set by myself');
            switch FitParaSet
                case {1}
                    if c == 1
                        const0 = [25 100;800 10000]; %Initial values for LSF. You can change this value for each rig.
                    elseif c == 2
                        const0 = [20 1000;1000 -1000]; %Initial values for Rig III?
                    elseif c>2
                        const00 = inputdlg({'Initial value 1 (default is 20)','Initial value 2 (default is 0)',...
                            'Initial value 3 (default is 1000)','Initial value 4 (default is 1000)'},...
                            'I could not find good initial values. Please enter initial values');
                        try
                            const0 = [str2double(const00{1}) str2double(const00{2});str2double(const00{3}) str2double(const00{4})];
                        catch
                            error('Error! Please enter numbers.')
                        end

                    else
                    end
                    c = c+1;

                case {2}
                    const00 = inputdlg({'Initial value 1 (default is 20)','Initial value 2 (default is 0)',...
                        'Initial value 3 (default is 1000)','Initial value 4 (default is 1000)'},...
                        'Please enter initial values');
                    try
                        const0 = [str2double(const00{1}) str2double(const00{2});str2double(const00{3}) str2double(const00{4})];
                    catch
                        error('Error! Please enter numbers.')
                    end
            end

        otherwise
            error('Error! Check the fitting result and tell me what I need to do.')

    end


end
close all

%% GriggsFinalCal_JAM_v3
HitPoint = -(A(2,2)-A(1,2))/(A(2,1)-A(1,1));% Disp. at the hit point from hitpointcal.m
PpSelect = menu('Pore pressure','Pp ultra high','Pp high','Pp low','Constant pressure','Other (check line 228)');

switch PpSelect
    case {1} % use Pp ultra high
        Pp_sample = ori(:,8);

    case {2} % use Pp high
        Pp_sample = ori(:,6);

    case {3} % use Pp low
        Pp_sample = ori(:,7);

    case {4} % use constant pressure
        Pp_sample = str2double(inputdlg('Pore pressure [MPa]'));

    case {5} % use other
        Pp_sample = 35.382.*ori(:,7) - 42.332; %GPA0022
        % Pp_sample = 36.969*ori(:,7) - 59.48; %GPA0030
        % Pp_sample = 33.79.*ori(:,7) - 45.387; %GPA0029

    otherwise
        error('Error! Select pore pressure.')
end

%% Row data
M = dataset2;
% Time [s], Load point disp [mm], Load [MPa], Pc [MPa], Temp [oC], Corrected load1 [MPa],Corrected load2 [MPa], Disp [mm]
Lm = length(dataset2);

%% Choose Data Reduction
DataReduction = menu('Data Reduction?','Yes','No','Yes, by decimate');
%'Yes';% Data reduction and averaging
%'No'; % Raw data
%'Decimate'; % Use dacimate function in Matlab

switch DataReduction
    case {1} % Moving average for data reduction, use below.
        AmongX = inputdlg('data is reduced to 1/X, X =');

    case {2} % Using raw data

    case {3} % Use decimate data resampling
        AmongX = inputdlg('data is reduced to 1/X, X =');

    otherwise
        error('Error!! Select Data Reduction')
end


%% Correction the overlap of the shear piston
ShearAreaCorr = menu ('Correction for general shear?','Thinning of sample','Thinning & area change','No','Constant volume');

%% Calculations
% M = [Time [s], Load point disp [mm], Load [MPa], Pc [MPa], Temp [oC], Corrected load1 [MPa], Corrected load2 [MPa], Axial disp [mm]];
% AAA = [Time [s], Load point displacement [mm], Axial displacement [mm], Axial strain, Shear displacement [mm],
%        Shear strain, Confinig pressure [MPa], Axial load [MPa], Differential stress [MPa], Effective normal stress [MPa],
%        Shear stress [MPa],Frictional coefficient, Temperature [oC]]

AAA = []; %empty matrix
AAA(:,1) = M(:,1); %Time
AAA(:,2) = M(:,2); % Load point disp
AAA(:,3) = M(:,2)-HitPoint-M(:,7)/Stff; % Axial disp
AAA(:,4) = AAA(:,3)/Sl; % Axial strain
AAA(:,5) = AAA(:,3)/(sin ((90-Theta)/180*pi)); % Shear displacement
AAA(:,6) = ((AAA(:,3))/(sin ((90-Theta)/180*pi)))/Th0; % Shear strain
AAA(:,7) = M(:,4)*P_factor + P_shift; %Confining pressure
AAA(:,8) = M(:,3)*Sap/Sa; % Axial load
AAA(:,9) = M(:,7)*Sap/Sa; % Differential stress
%AAA(:,8) = M(:,3); % Axial load
%AAA(:,9) = M(:,7); % Differential stress
AAA(:,10) = AAA(:,9)*(sin (Theta/180*pi))^2 + M(:,4) - Pp_sample; % Effective normal stress
AAA(:,11) = AAA(:,9)* sin (Theta/180*pi)*cos (Theta/180*pi); % Shear stress
AAA(:,12) = AAA(:,11)./AAA(:,10); % Nominal frictional coefficient
AAA(:,13) = M(:,5); % Temperature
AAA(:,14) = Th0;
AAA(:,15) = Pp_sample;
AAA(:,16) = ori(:,6); % Pp up
AAA(:,17) = ori(:,7); % Pp low
AAA(:,18) = ori(:,8); % Pp ultrahigh
AAA(:,19) = ori(:,10); % Pp disp

switch ShearAreaCorr
    case {2} % Thinning & area
        dz1total=(Th0-Thf)/sin(Theta/180*pi); %total shortening
        proportion=dz1total/max(AAA(:,3)); %proportion of shortening to total virtical displacement
        dx1=proportion.*AAA(:,3);%vertical displacment resulting in shortening assuming constant rate
        dx2=AAA(:,3)-dx1;%vertical displacment resolved in simple shear
        Th=Th0-dx1.*sin(Theta/180*pi);%instantaneous thickness assuming constant shortening rate
        AAA(:,5) = dx2/(sin ((90-Theta)/180*pi)); % Shear displacement
        uuu = uB*dx2/max(dx2); %- Th/tan(Theta); %Shear disp for area correction
        uuu(uuu<0)=0; %treat negative value as 0
        SapOverlap = 2^0.5*Sd*Sd/2*acos(uuu/(2^0.5*Sd))-Sd/2*uuu.*sin(acos(uuu/(2^0.5*Sd)));
        AAA(:,6) = AAA(:,5)./Th; % Shear strain
        AAA(:,10) = AAA(:,10).*Psa./SapOverlap; % Effective normal stress
        AAA(:,11) = AAA(:,11).*Psa./SapOverlap; % Shear stress
        AAA(:,9) = AAA(:,11)*3^0.5;  % Equivalent stress
        AAA(:,14) = Th;
        AAA(:,15) = Pp_sample;

    case {3} % No

    case {1} % Thinning of the sample layer
        dz1total=(Th0-Thf)/sin(Theta/180*pi); %total shortening
        proportion=dz1total/max(AAA(:,3)); %proportion of shortening to total virtical displacement
        dx1=proportion.*AAA(:,3); %vertical displacment resulting in shortening assuming constant rate
        dx2=AAA(:,3)-dx1; %vertical displacment resolved in simple shear
        Th=Th0-dx1.*sin(Theta/180*pi); %instantaneous thickness assuming constant shortening rate

        AAA(:,5) = dx2/(sin ((90-Theta)/180*pi)); % Shear displacement
        AAA(:,6) = AAA(:,5)./Th; % Shear strain
        AAA(:,10) = AAA(:,10); % Effective normal stress
        AAA(:,11) = AAA(:,11); % Shear stress
        AAA(:,9) = AAA(:,11)*3^0.5;  % Equivalent stress
        AAA(:,14) = Th;
        AAA(:,15) = Pp_sample;

    case {4} % constant volume
        AAA(:,9) = AAA(:,9).*(1-AAA(:,3)./Sl); % Differential stress with area change assuming a const volume

    otherwise
        error('Error!! Select ShearAreaCorr')
end

%% Data Reduction
MMM = [];
switch DataReduction
    case {1} % Moving average for data reduction, use below.
        MM = ones(size(AAA));
        ReSumplRate = str2double(AmongX);
        a = ReSumplRate; %average among 'a' data
        b = ones(1,a);
        S = a; %data reduced to 1/S
        n = 1:S:Lm;
        MM(:,1) = AAA(:,1);
        MM(:,2:end) = filter(b,a,AAA(:,2:end));
        MMM = MM(n,:);

    case {2} % Using raw data
        MMM = AAA;

    case {3} % Use decimate data resampling
        ReSumplRate = str2double(AmongX);
        S =  ReSumplRate;
        for i=1:length(AAA(1,:))
            MMM(:,i)=decimate(AAA(:,i),S);
        end

    otherwise
        error('Error!! Select Data Reduction')
end

M = []; %empty matrix
MM = []; %empty matrix

%% Plot
QuickPlot = menu('Quick Plot','Differential stress','Shear stress','No plot');
switch QuickPlot
    case {1} %Axial stress
        [AX, H1, H2] = plotyy(MMM(:,3), MMM(:,8),MMM(:,3), MMM(:,9));
        xlabel('Axial displacement [mm]')
        set(get(AX(1),'Ylabel'),'String','Axial stress [MPa]')
        set(get(AX(2),'Ylabel'),'String','Differential stress [MPa]')
        legend([H1, H2], 'Axial stress [MPa]', 'Differential stress [MPa]')

    case {2} % Shear stress
        [AX, H1, H2] = plotyy(MMM(:,3), MMM(:,8),MMM(:,3), MMM(:,11));
        xlabel('Axial displacement [mm]')
        set(get(AX(1),'Ylabel'),'String','Axial stress [MPa]')
        set(get(AX(2),'Ylabel'),'String','Shear stress [MPa]')
        legend([H1, H2], 'Axial stress [MPa]', 'Shear stress [MPa]')

    case {3} % No plot

    otherwise

end


%% File Export as .csv file
switch ShearAreaCorr
    case {1,2} % General shear
        str = {'Time [s]', 'Load point displacement [mm]', 'Axial displacement [mm]', 'Axial strain', 'Shear displacement [mm]',...
            'Shear strain', 'Confinig pressure [MPa]', 'Axial load [MPa]','Equivalent stress [MPa]', 'Effective normal stress [MPa]',...
            'Shear stress [MPa]','Friction coefficient', 'Temperature [oC]','Gouge/wafer thickness [mm]','Pore pressure [MPa]',...
            'Pp high [MPa]','Pp low [MPa]','Pp ultrahigh [MPa]','Pp disp [mm]'};

    otherwise % Axial compression
        str = {'Time [s]', 'Load point displacement [mm]', 'Axial displacement [mm]', 'Axial strain', 'Shear displacement [mm]',...
            'Shear strain', 'Confinig pressure [MPa]', 'Axial load [MPa]','Differential stress [MPa]', 'Effective normal stress [MPa]',...
            'Shear stress [MPa]','Friction coefficient', 'Temperature [oC]','Gouge/wafer thickness [mm]','Pore pressure [MPa]'...
            'Pp high [MPa]','Pp low [MPa]','Pp ultrahigh [MPa]','Pp disp [mm]'};
end

    savefile= uiputfile('GPA00out07162021.csv', 'Save a File');
try
    fid = fopen(savefile, 'wt');
    csvFun = @(x)sprintf('%s,',x);
    xchar = cellfun(csvFun, str, 'UniformOutput', false);
    xchar = strcat(xchar{:});
    xchar = strcat(xchar(1:end-1),'\n');
    fprintf(fid,xchar);
    dlmwrite(savefile, MMM, '-append','precision', 7);
catch
end
%% END


%% local functions
function Y = linear2(para,x)

y1 = para(1,1)*x + para(1,2);
y2 = para(2,1)*x + para(2,2);
for i=1:1:length(x)
    if y1(i)>y2(i)
        Y(i) = y1(i);
    elseif y1(i)<=y2(i)
        Y(i) = y2(i);
    end
end
Y=Y';
end

function  [const hitpointxy] = hitpointfit2(x,y,const0)
const = lsqcurvefit(@linear2,const0,x,y);

if const(1,1)>const(2,1)
    const = flipud(const);
else
end

modely = linear2(const,x);
hitpointxy =[-const(1,1) 1;-const(2,1) 1]\[const(1,2);const(2,2)];
plot(x,y,x,modely);
end
