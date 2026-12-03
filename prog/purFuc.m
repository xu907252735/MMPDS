function [Purity] = purFuc(Y, predY)
    
    predLidx = unique(predY); 
    pred_classnum = length(predLidx);
    correnum = 0;
    
    for ci = 1:pred_classnum
        incluster = Y(predY == predLidx(ci));
        inclunub = histcounts(incluster, 1:max(incluster)+1);
        correnum = correnum + max(inclunub);
    end
    Purity = correnum / length(predY);
end
