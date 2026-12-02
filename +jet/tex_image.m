function html = tex_image(tex)
%TEX_IMAGE  Typeset a LaTeX formula with MATLAB's own LaTeX interpreter and return it as an inline HTML image (base64 PNG).
%   html = jet.tex_image('\frac{p_0}{p}=\left(1+\frac{\gamma-1}{2}M^2\right)^{\gamma/(\gamma-1)}')
%   Works offline and needs no toolboxes. Results are cached for the session. If rendering fails the formula is shown as plain text.
persistent cache
if isempty(cache), cache = containers.Map('KeyType', 'char', 'ValueType', 'char'); end
if isKey(cache, tex), html = cache(tex); return, end
try
    f = figure('Visible', 'off', 'Color', 'w', 'Position', [0 0 1500 300], 'MenuBar', 'none', 'ToolBar', 'none');
    a = axes(f, 'Position', [0 0 1 1], 'Visible', 'off');
    text(a, 0.02, 0.5, ['$' tex '$'], 'Interpreter', 'latex', 'FontSize', 17, 'Units', 'normalized', 'VerticalAlignment', 'middle');
    drawnow;  img = print(f, '-RGBImage', '-r192');  close(f);
    mask = any(img < 235, 3);  rr = find(any(mask, 2));  cc = find(any(mask, 1));
    pad = 6;  r1 = max(1, rr(1) - pad);  r2 = min(size(img, 1), rr(end) + pad);  c1 = max(1, cc(1) - pad);  c2 = min(size(img, 2), cc(end) + pad);
    img = img(r1:r2, c1:c2, :);
    tmp = [tempname '.png'];  imwrite(img, tmp);  fid = fopen(tmp, 'rb');  b = fread(fid, Inf, '*uint8');  fclose(fid);  delete(tmp);
    html = sprintf('<div class="eq"><img width="%d" src="data:image/png;base64,%s"></div>', round(size(img, 2)*0.4), char(matlab.net.base64encode(b)));
catch
    html = ['<div class="eq"><code>' tex '</code></div>'];
end
cache(tex) = html;
end
