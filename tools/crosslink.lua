-- tools/crosslink.lua - links to pages the current site profile does not render
-- become absolute URLs on the site that does.
--
-- In plain words: the single-cell and bulk sites are rendered from the same
-- sources. A shared page (design, methods, Troubleshooting) links to steps of
-- both tracks; on the bulk site a link to guides/07_pseudobulk_de.qmd would be
-- dead, so this filter turns it into https://.../sc/guides/07_pseudobulk_de.html.
-- Which site owns a page follows the same rules as the render lists in
-- _quarto-sc.yml and _quarto-bulk.yml (keep the three in step). The site URLs
-- come from _variables.yml through the sc_url / bulk_url keys set in the
-- profile files. Enabled in _quarto.yml (filters:).
local profile = nil
local vars = nil

local function site_of(path)
  -- path relative to the project root, e.g. guides/B04_bulk_de.qmd
  local f = path:match("([^/]+)$") or path
  if path:match("^guides/") then
    local both = {["00_stage_check.qmd"]=1, ["render_report.qmd"]=1, ["tools.qmd"]=1}
    if both[f] then return "both" end
    if f:match("^BA?%d") or f:match("^submit_bulk") then return "bulk" end
    return "sc"
  end
  if path == "bulk_steps.qmd" or path == "learn/bulk_concepts.qmd" or path == "learn/nfcore.qmd" then return "bulk" end
  if path == "sc_steps.qmd" then return "sc" end
  local sc_learn = {concepts=1, atac_concepts=1, other_toolchains=1, beyond=1, annotation_isoseq=1, conserved_elements=1, worked_example=1}
  local l = path:match("^learn/([%w_]+)%.qmd$")
  if l and sc_learn[l] then return "sc" end
  return "both"
end

local function normalise(dir, target)
  -- resolve ../ and ./ against the directory of the current input file
  local parts = {}
  for p in (dir .. "/" .. target):gmatch("[^/]+") do
    if p == ".." then table.remove(parts) elseif p ~= "." then table.insert(parts, p) end
  end
  return table.concat(parts, "/")
end

return {
  { Meta = function(m)
      profile = m.site_profile and pandoc.utils.stringify(m.site_profile) or nil
      vars = {sc = m.sc_url and pandoc.utils.stringify(m.sc_url), bulk = m.bulk_url and pandoc.utils.stringify(m.bulk_url)}
    end },
  { Link = function(el)
      if not profile or profile == "root" then return nil end
      local t = el.target
      if t:match("^%a+:") or t:match("^#") or t:match("^/") then return nil end
      local path, anchor = t:match("^([^#]*)(#?.*)$")
      if not path:match("%.qmd$") then return nil end
      local input = quarto.doc.input_file
      local root = quarto.project.directory
      local rel = input:sub(#root + 2)
      local dir = rel:match("^(.*)/[^/]+$") or ""
      local full = normalise(dir, path)
      local site = site_of(full)
      if site == "both" or site == profile then return nil end
      local base = vars[site]
      if not base then return nil end
      el.target = base .. "/" .. full:gsub("%.qmd$", ".html") .. anchor
      el.classes:insert("xsite")   -- styles.css marks it with an arrow: the reader leaves for the other site
      return el
    end }
}
