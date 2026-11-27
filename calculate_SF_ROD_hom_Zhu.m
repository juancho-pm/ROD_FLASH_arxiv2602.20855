function [SF_conv, SF_FLASH] = calculate_SF_ROD_hom_Zhu(u0, alpha, beta, D, dose_rate, km, OER_a0, OER_b0, G0, k_ROD)

%INFO: function computing the effect of ROD on the surviving fraction SF for
%homogeneously oxygenated cells, by using Zhu's et al method

%INPUTS
%u0: oxygenation level [mmHg]
%alpha: LQ linear parameter
%beta: LQ quadratic parameter
%D: dose
%dose_rate: dose rate
%km: OER k-parameter (oxygen partial pressure at which the OERs equal the
    %half-maximum value)
%OER_a0: maximum OER alpha
%OER_b0: maximum OER beta
%G0: radiolytic consumption rate
%k_ROD: ROD k-parameter


%OUTPUTS
%SF_conv: surviving fraction for CONV-RT
%SF_FLASH: surviving fraction for FLASH-RT (Zhu's method), ventor
%containing the SF dor each time step from 0 to T

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%Conventional
SF_conv = calculateSF(u0, alpha, beta, D, km, OER_a0, OER_b0);

%FLASH
treatment_time = D/dose_rate;

dt=1e-6;
tspan = (0: dt: treatment_time);

[t,u] = ode45(@(t,u) -D/treatment_time*G0*u/(k_ROD+u), tspan, u0);


%delta_D=1;
%dD=dose_rate*delta_D/dt;
%vector_D=0:delta_D:D;

for i=1:length(t)

    if i==1
        SF_FLASH(i)=1;
    else
        [OER_a, OER_b] = getOERs(u(i), km, OER_a0, OER_b0);
        a=alpha./OER_a;
        b=beta./(OER_b^2);

        D1=(i-1)*dt*dose_rate;
        D2=(i-2)*dt*dose_rate;

        SF1=exp(-a*D1-b*D1^2);
        SF2=exp(-a*D2-b*D2^2);

        SF_FLASH(i)=SF_FLASH(i-1)*SF1/SF2;

    end

end


end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function [OER_a, OER_b] = getOERs(u, K, OER_ma, OER_mb)
%Oxygen Enhacement Ratio Sovik et al. (2006)

    OER_a = OER_ma.*(u+K)./((u.*OER_ma)+K);
    OER_b = OER_mb.*(u+K)./((u.*OER_mb)+K);

end
