function [SF_conv, SF_FLASH] = calculate_SF_ROD_hom(u0, alpha, beta, D, dose_rate, km, OER_a0, OER_b0, G0, k_ROD)

%INFO: function computing the effect of ROD on the surviving fraction SF for
%homOgeneously oxygenated cells, by using different methods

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
%SF_FLASH: surviving fraction for FLASH-RT (different methods)



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%Conventional
SF_conv = calculateSF(u0, alpha, beta, D, km, OER_a0, OER_b0);

%FLASH
treatment_time = D/dose_rate;

dt=1e-5;
tspan = (0: dt: treatment_time);

%oxygen dynamics
[t,u] = ode45(@(t,u) -D/treatment_time*G0*u/(k_ROD+u), tspan, u0);


SF_dif(length(tspan))=0;
SF_dif(1) = 1;

SF_t(length(tspan)-1)=0;

v_alpha(length(tspan)-1)=0;
v_beta(length(tspan)-1)=0;

v_OER(length(tspan)-1)=0;
f = @(t,y,alpha,beta) y*(-alpha*dose_rate-2*beta*dose_rate^2*t);


for i=1:length(t)-1


    %method 5 (article): LQ dif
    [OER_a, OER_b] = getOERs(u(i), km, OER_a0, OER_b0);
    a=alpha./OER_a;
    b=beta./(OER_b^2);

    [OER_a_2, OER_b_2] = getOERs(u(i+1), km, OER_a0, OER_b0);
    a2=alpha./OER_a_2;
    b2=beta./(OER_b_2^2);


    %Rutge-Kutta
        
    k_1 = f(t(i), SF_dif(i), a, b);
    k_2 = f(t(i)+0.5*dt, SF_dif(i)+0.5*dt*k_1, (a+a2)/2, (b+b2)/2);
    k_3 = f((t(i)+0.5*dt), (SF_dif(i)+0.5*dt*k_2), (a+a2)/2, (b+b2)/2);
    k_4 = f((t(i)+dt), (SF_dif(i)+k_3*dt), a2, b2);

    SF_dif(i+1) = SF_dif(i) + (1/6)*(k_1+2*k_2+2*k_3+k_4)*dt;



    %method 1 (article): Taylor, averaging SF
    SF_t(i)=exp(-a*D-b*D^2);


    %method 2 (article): Song, averaging alpha and beta
    v_alpha(i)=a;
    v_beta(i)=b;


    %method 3 (article): Petersson, averaging OERs
    v_OER(i)=1/OER_a;


end

%method 5 (article): LQ dif
SF_FLASH(1) = SF_dif(end);%RK

%method 1 (article) 2: Taylor, averaging SF
SF_FLASH(2) = mean(SF_t);

%method 2 (article): Song, averaging alpha and beta
SF_FLASH(3) = exp(-mean(v_alpha)*D-mean(v_beta)*D^2);

%method 3 (article): Petersson, averaging OERs
SF_FLASH(4) = exp(-(alpha)*mean(v_OER)*D-(beta)*(mean(v_OER)^2)*D^2);


end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function [OER_a, OER_b] = getOERs(u, K, OER_ma, OER_mb)
%Oxygen Enhacement Ratio Sovik et al. (2006)

    OER_a = OER_ma.*(u+K)./((u.*OER_ma)+K);
    OER_b = OER_mb.*(u+K)./((u.*OER_mb)+K);

end
