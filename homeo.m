%% Homeostatic plasticity
%%{
    1/Rwmax
    homeotype = 2;
    homeopre = 0;

    WJee = WJee_; 
    
    if homeopre
        Sw1 = sum(WJee, 1);
        Homeo1 = min(1, Sw0./Sw1);
        WJee = WJee.*Homeo1;    
    end
    
    Sw2 = sum(WJee, 2);
    
    %Sw0 is set in prepenc
    switch homeotype
        case 1
            Homeo2 = min(1, Sw0./Sw2);
            WJee = WJee.*Homeo2;
        case 2
            Homeo2 = Sw0./Sw2;
            hdx2 = find(Homeo2<Rwmax);
            WJee(hdx2,:) = WJee(hdx2,:).*Homeo2(hdx2)/Rwmax;
        case 3
            Homeo2 = (Sw0+0.5*(Sw2-Sw0))./ Sw2; % %
            hdx2 = find(Homeo2<1);
            WJee(hdx2,:) = WJee(hdx2,:).*Homeo2(hdx2);
    end
    
    WJe = [WJee; WJie]; 
    
    % figure(100); clf; histogram(WJee(1:Nam, 1:Nam)); axis([0 Gacmax 0 3000]);
    showWJ;
%%}
