for M = 'NF'
  for DS = {'lines','thick2'}
    D = jl_load(M, DS{1});
    for ai = 1:3
      u = D.chArea == ai & D.SNRch > 0.7; uu = D.aSite(u,:) ~= 0;
      dp = D.dpx(u,:); W = repmat(D.wImg', sum(u), 1);
      fprintf('  %s: %d sites SNR>.7 with RF on object; units %d; dpx %s; GC %s\n', D.areaNames{ai}, sum(any(uu,2)), sum(uu(:)), ...
        mat2str(round(prctile(dp(uu),[5 50 95]))), mat2str(round(prctile(dp(uu)./W(uu),[5 50 95]),1)));
      if ai==1, for w = unique(D.wImg)', s = uu & W==w; fprintf('    w=%g: units %d, dpx %s\n', w, sum(s(:)), mat2str(round(prctile(dp(s),[5 50 95])))); end; end
    end
    clear D
  end
end
