-- tools/valfig.lua - the {{< valfig <file> >}} shortcode (item 11).
--
-- In plain words: a step page asks for a figure from the validation run by its
-- file name, e.g. {{< valfig 03_qc_violin.png >}}. When
-- images/validation/<file> exists (tools/collect_validation_figures.sh copies
-- it there after an accepted run), the page shows it with the caption from
-- config/validation_figures.tsv; until then the shortcode writes nothing, so a
-- page never shows a broken image. Registered in _quarto.yml (shortcodes:).

local captions = nil
local function load_captions(root)
  captions = {}
  local f = io.open(root .. "/config/validation_figures.tsv", "r")
  if not f then return end
  for line in f:lines() do
    if not line:match("^#") then
      local _, _, file, caption = line:match("^([^\t]*)\t([^\t]*)\t([^\t]*)\t([^\t]*)")
      if file then captions[file] = caption end
    end
  end
  f:close()
end

return {
  ["valfig"] = function(args)
    local file = pandoc.utils.stringify(args[1] or "")
    if file == "" then return pandoc.Null() end
    local root = quarto.project.directory
    if not captions then load_captions(root) end
    local path = root .. "/images/validation/" .. file
    local fh = io.open(path, "r")
    if not fh then return pandoc.Null() end
    fh:close()
    -- the link is relative to the page: count the folders between it and the project root
    local rel = quarto.doc.input_file:sub(#root + 2)
    local _, depth = rel:gsub("/", "")
    local src = string.rep("../", depth) .. "images/validation/" .. file
    local caption = captions[file] or "From the validation run."
    -- raw HTML: Quarto 1.8 cannot place a pandoc.Figure returned by a shortcode
    local esc = caption:gsub("&", "&amp;"):gsub("<", "&lt;"):gsub(">", "&gt;"):gsub('"', "&quot;")
    return pandoc.RawBlock("html", '<figure class="figure valfig"><img src="' .. src .. '" class="img-fluid figure-img" alt="' ..
                           esc .. '" loading="lazy"><figcaption>' .. esc .. '</figcaption></figure>')
  end
}
