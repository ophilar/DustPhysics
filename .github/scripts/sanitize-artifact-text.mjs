import { promises as fs } from 'node:fs'
import path from 'node:path'

const textExtensions = new Set(['.csv', '.json', '.jsonl', '.log', '.md', '.out', '.sarif', '.txt', '.xml', '.yaml', '.yml'])
const secretName = /(API_KEY|PASSWORD|SECRET|TOKEN)/i

const replacements = []
for (const [name, value] of Object.entries(process.env)) {
  if (secretName.test(name) && value && value.length >= 8) replacements.push([value, '<redacted-secret>'])
}
for (const name of ['GITHUB_WORKSPACE', 'RUNNER_TEMP', 'RUNNER_TOOL_CACHE', 'HOME']) {
  if (process.env[name]) replacements.push([process.env[name], '<runner-path>'])
}

async function walk(directory) {
  for (const entry of await fs.readdir(directory, { withFileTypes: true })) {
    if (entry.name === '.git' || entry.name === 'node_modules') continue
    const filePath = path.join(directory, entry.name)
    if (entry.isDirectory()) await walk(filePath)
    else if (textExtensions.has(path.extname(entry.name).toLowerCase())) {
      let text = await fs.readFile(filePath, 'utf8')
      const original = text
      for (const [value, replacement] of replacements) text = text.split(value).join(replacement)
      text = text.replace(/\/home\/runner\/work\/[^\s'"`]+/g, '<runner-path>')
      text = text.replace(/[A-Z]:\\Users\\runneradmin\\[^\s'"`]+/gi, '<runner-path>')
      if (text !== original) await fs.writeFile(filePath, text)
    }
  }
}

await walk(process.cwd())
