// [B4] browser checks for sheaf_nma.html (Chromium, Firefox, WebKit). Run: cd tests/playwright && npx playwright test
// The page is a single self-contained file, opened via file:// (no server).
// Reference values: ../r_reference/netmeta_reference.json (netmeta; written by ../r_reference/netmeta_reference.R).
import { test, expect } from "@playwright/test";
import fs from "node:fs";
import path from "node:path";
import { fileURLToPath, pathToFileURL } from "node:url";

const HERE = path.dirname(fileURLToPath(import.meta.url));
const ROOT = path.resolve(HERE, "..", "..");
const PAGE = pathToFileURL(path.join(ROOT, "sheaf_nma.html")).href;
const REF = JSON.parse(fs.readFileSync(path.join(ROOT, "tests", "r_reference", "netmeta_reference.json"), "utf8"));
const fixture = (n) => fs.readFileSync(path.join(ROOT, "tests", "fixtures", n + ".csv"), "utf8");

const H = "study,treat1,treat2,effect,se\n";

async function analyseCustom(page, csv) {
  await page.selectOption("#datasetSelect", "custom");
  await page.fill("#dataTextarea", csv);
  await page.getByRole("button", { name: "Analyze Consistency" }).click();
  return (await page.locator("#analysisStatus").textContent()) || "";
}

test.beforeEach(async ({ page }) => {
  const errors = [];
  page.on("pageerror", (e) => errors.push(String(e)));
  await page.goto(PAGE);
  await expect(page.locator("#datasetSelect")).toBeVisible();
  expect(errors, "uncaught page errors on load").toEqual([]);
});

test("in-page self-tests all pass", async ({ page }) => {
  await page.evaluate(() => runTests());
  await expect(page.locator("#testResults .test-summary")).toContainText("Failed: 0");
});

test("row with SE = 0 is refused with a named reason, not dropped", async ({ page }) => {
  const status = await analyseCustom(page, H + "s1,A,B,0.2,0.1\ns2,B,C,0.1,0\ns3,A,C,0.35,0.12\n");
  expect(status).toMatch(/^Error: .*se > 0/);
});

test("disconnected network is refused with a named reason", async ({ page }) => {
  const status = await analyseCustom(page, H + "s1,A,B,0.1,0.2\ns2,B,C,0.2,0.2\ns3,A,C,0.3,0.2\nt1,D,E,0.1,0.2\n");
  expect(status).toMatch(/^Error: .*disconnected/);
});

test("multi-arm study is refused with a named reason", async ({ page }) => {
  const status = await analyseCustom(page, H + "m1,A,B,0.2,0.15\nm1,A,C,0.5,0.16\nm1,B,C,0.3,0.14\ns2,A,B,0.1,0.2\n");
  expect(status).toMatch(/^Error: Multi-arm studies are not supported/);
});

test("quoted study label with a comma is one field", async ({ page }) => {
  const status = await analyseCustom(page, H + '"Smith, 2001",A,B,0.2,0.1\n"Lee, 2002",B,C,0.1,0.1\n"Wu, 2003",A,C,0.35,0.12\n');
  expect(status).toMatch(/^Analysis complete\. 3 treatments, 3 edges/);
});

for (const name of Object.keys(REF.networks).sort()) {
  const ref = REF.networks[name];
  test(`${name}: page Q equals netmeta between-designs Q`, async ({ page }) => {
    const r = await page.evaluate((csv) => {
      const res = sheafAnalysis(buildNetwork(parseContrastCSV(csv)));
      return { q: res.q, qDf: res.qDf };
    }, fixture(name));
    expect(r.qDf).toBe(ref.between_df);
    expect(Math.abs(r.q - ref.between_q)).toBeLessThanOrEqual(1e-8 * Math.max(1, ref.between_q));
  });
}

test("results label the statistic as a Q with df, not an inconsistency index", async ({ page }) => {
  await page.getByRole("button", { name: "Analyze Consistency" }).click();
  await expect(page.locator("#networkSummary")).toContainText("Q");
  await expect(page.locator("body")).not.toContainText("Global Inconsistency Index");
});
