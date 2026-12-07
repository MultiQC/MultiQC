import DOMPurify from "dompurify";
import {
  ANTHROPIC_API_VERSION,
  ANTHROPIC_FALLBACK_BETA,
  claudeDefaultMaxTokens,
  claudeSupportsServerFallbacks,
  claudeThinkingStyle,
  parseContextOverflow,
  parseModel,
  repairRejectedField,
} from "./ai-models.js";

function handleStreamError(error) {
  const text = error?.message ?? String(error);
  if (text.includes("Failed to fetch")) {
    return "Failed to connect to AI provider. Please check your internet connection and the API key, and try again.";
  }
  return text;
}

// Model settings from the MultiQC config, see _ai_js_config() in multiqc/core/ai.py
function modelConfig() {
  return window.aiModelConfig || {};
}

const OPENAI_REQUIRED_FIELDS = ["model", "messages", "stream"];
const ANTHROPIC_REQUIRED_FIELDS = ["model", "messages", "max_tokens", "stream"];

// Merge extra request fields into a body. A null value removes the field.
function applyExtraOptions(body, extraOptions) {
  for (const [key, value] of Object.entries(extraOptions || {})) {
    if (key === "thinking_budget_tokens") continue; // a MultiQC setting from older versions
    if (value === null) delete body[key];
    else body[key] = value;
  }
  return body;
}

// The `thinking` field for a Claude model, if extended thinking is turned on in the config
function claudeThinking(info) {
  const config = modelConfig();
  if (!config.extendedThinking) return null;
  const style = claudeThinkingStyle(info);
  if (style === "adaptive") return { type: "adaptive" };
  if (style === "budget") return { type: "enabled", budget_tokens: config.thinkingBudgetTokens || 10000 };
  return null;
}

// Only what was asked for is sent, so each model runs with its own defaults
function openAiBody(modelName, content, extraOptions) {
  const config = modelConfig();
  const info = parseModel(modelName);
  const body = { model: modelName, messages: [{ role: "user", content: content }], stream: true };
  if (config.reasoningEffort) body.reasoning_effort = config.reasoningEffort;
  if (config.maxCompletionTokens) body.max_completion_tokens = config.maxCompletionTokens;
  if (info.vendor === "anthropic") {
    const thinking = claudeThinking(info); // Claude behind an OpenAI-compatible gateway
    if (thinking) body.thinking = thinking;
  }
  return applyExtraOptions(body, extraOptions);
}

// Tokens to leave free in the context window for the answer
export function outputTokens(modelName) {
  const config = modelConfig();
  const info = parseModel(modelName);
  if (info.vendor !== "anthropic") return config.maxCompletionTokens || 4096;
  let tokens = config.maxCompletionTokens || claudeDefaultMaxTokens(info);
  const thinking = claudeThinking(info);
  if (thinking && thinking.budget_tokens) tokens = Math.max(tokens, thinking.budget_tokens + 4096); // the budget must be below max_tokens
  return tokens;
}

function anthropicBody(modelName, content, extraOptions, serverFallbacks) {
  const config = modelConfig();
  const info = parseModel(modelName);
  const thinking = claudeThinking(info);
  const body = {
    model: modelName,
    max_tokens: outputTokens(modelName),
    messages: [{ role: "user", content: content }],
    stream: true,
  };
  if (thinking) body.thinking = thinking;
  if (config.reasoningEffort) body.output_config = { effort: config.reasoningEffort };
  // Re-run a refused request on another model instead of returning the refusal
  if (serverFallbacks && claudeSupportsServerFallbacks(info)) body.fallbacks = "default";
  return applyExtraOptions(body, extraOptions);
}

// The API key header for a custom endpoint: ai_auth_type, or the API style's own header
function customAuthHeaders(apiKey, defaultHeader) {
  if (!apiKey) return {};
  const authType = modelConfig().customAuthType || defaultHeader;
  if (authType === "bearer") return { Authorization: `Bearer ${apiKey}` };
  return { [authType]: apiKey };
}

// Request fields a model has rejected, left out of later requests
const rejectedFields = new Set();

// POST a request. If the provider rejects an optional field, send the request again without it.
async function postWithRepair(url, headersFor, body, requiredFields) {
  body = Object.fromEntries(Object.entries(body).filter(([key]) => !rejectedFields.has(`${url} ${body.model} ${key}`)));
  for (let attempt = 0; attempt < 6; attempt++) {
    const response = await fetch(url, { method: "POST", headers: headersFor(body), body: JSON.stringify(body) });
    if (response.ok) return response;

    const text = await response.text();
    let message = text;
    let param = null;
    try {
      const data = JSON.parse(text);
      const error = data.error ?? data;
      message = (typeof error === "object" ? error.message : error) || text;
      param = typeof error?.param === "string" ? error.param : null;
    } catch {}

    if ([400, 422].includes(response.status) && !parseContextOverflow(message)) {
      const repaired = repairRejectedField(body, message, param, requiredFields);
      if (repaired) {
        console.warn(`The AI provider rejected '${repaired.field}' for ${body.model} (${message}). Retrying.`);
        if (repaired.dropped) rejectedFields.add(`${url} ${body.model} ${repaired.field}`);
        body = repaired.body;
        continue;
      }
    }
    throw new Error(`HTTP ${response.status}: ${message}`);
  }
  throw new Error("The AI provider rejected the request");
}

window.runStreamGeneration = function ({
  onStreamStart,
  onStreamNewToken,
  onStreamError,
  onStreamComplete,
  onStreamRestart = () => {},
  systemPrompt,
  userMessage,
  tags = [],
  title = "",
}) {
  const providerId = $("#ai-provider").val();
  const provider = window.AI_PROVIDERS[providerId];
  const modelName = $("#ai-model").val();
  const apiKey = $("#ai-api-key").val();
  const customEndpoint = $("#ai-endpoint").val();

  const fetchOptions = {
    method: "POST",
    headers: {
      "Content-Type": "application/json",
    },
  };

  if (provider.name === "Seqera AI") {
    if (apiKey) {
      fetchOptions.headers.Authorization = `Bearer ${apiKey}`;
    }
    fetchOptions.body = JSON.stringify({
      message: title + "\n\n:::details\n\n" + systemPrompt + "\n\n" + userMessage + "\n\n:::\n\n",
      stream: true,
      tags: ["multiqc", ...tags],
      title: title,
    });

    const seqeraUrl = ($("#ai-seqera-endpoint").val() || seqeraApiUrl).replace(/\/+$/, "");
    fetch(`${seqeraUrl}/internal-ai/report-summary`, fetchOptions)
      .then((response) => {
        if (!response.ok) {
          return response.json().then((errorData) => {
            // Reported once, by the .catch() below
            throw new Error(
              `HTTP ${response.status}: ${response.statusText} ${(typeof errorData.detail === "string" && errorData.detail) || errorData.error?.message || "Unknown error"}`,
            );
          });
        }
        return response.body.getReader();
      })
      .then((reader) =>
        decodeStream(
          providerId,
          reader,
          onStreamStart,
          onStreamNewToken,
          onStreamError,
          onStreamComplete,
          onStreamRestart,
        ),
      )
      .catch((error) => {
        onStreamError(handleStreamError(error));
      });
    return;
  }

  const isCustom = provider.name === "Custom";
  let extraOptions = aiConfigExtraQueryOptions;
  if (isCustom) {
    try {
      extraOptions = JSON.parse($("#ai-query-options").val() || "{}");
    } catch (e) {
      console.error("Error parsing extra query options", e);
    }
  }
  const claudeStyle = provider.name === "Anthropic" || (isCustom && modelConfig().customApiStyle === "anthropic");

  if (provider.name === "OpenAI" || (isCustom && !claudeStyle)) {
    const body = openAiBody(modelName, systemPrompt + "\n\n" + userMessage, extraOptions);
    const endpoint = isCustom ? customEndpoint : "https://api.openai.com/v1/chat/completions";
    const headersFor = () => ({
      "Content-Type": "application/json",
      ...(isCustom ? customAuthHeaders(apiKey, "bearer") : { Authorization: `Bearer ${apiKey}` }),
    });

    postWithRepair(endpoint, headersFor, body, OPENAI_REQUIRED_FIELDS)
      .then((response) =>
        decodeStream(
          providerId,
          response.body.getReader(),
          onStreamStart,
          onStreamNewToken,
          onStreamError,
          onStreamComplete,
          onStreamRestart,
        ),
      )
      .catch((error) => onStreamError(handleStreamError(error)));
  } else if (claudeStyle) {
    const config = modelConfig();
    const body = anthropicBody(modelName, systemPrompt + "\n\n" + userMessage, extraOptions, !isCustom);
    const endpoint = isCustom ? customEndpoint : "https://api.anthropic.com/v1/messages";
    const headersFor = (b) => {
      const headers = {
        "Content-Type": "application/json",
        "anthropic-version": config.anthropicApiVersion || ANTHROPIC_API_VERSION,
        ...(isCustom
          ? customAuthHeaders(apiKey, "x-api-key")
          : { "x-api-key": apiKey, "anthropic-dangerous-direct-browser-access": "true" }),
      };
      if (b.fallbacks) headers["anthropic-beta"] = config.anthropicFallbackBeta || ANTHROPIC_FALLBACK_BETA;
      return headers;
    };

    postWithRepair(endpoint, headersFor, body, ANTHROPIC_REQUIRED_FIELDS)
      .then((response) =>
        decodeStream(
          "anthropic",
          response.body.getReader(),
          onStreamStart,
          onStreamNewToken,
          onStreamError,
          onStreamComplete,
          onStreamRestart,
        ),
      )
      .catch((error) => onStreamError(handleStreamError(error)));
  } else {
    onStreamError(`Unsupported AI provider: ${provider.name}`);
  }
};

function decodeStream(
  providerId,
  reader,
  onStreamStart,
  onStreamNewToken,
  onStreamError,
  onStreamComplete,
  onStreamRestart = () => {},
) {
  // Decode the stream. Supports Anthropic and OpenAI streaming responses
  const decoder = new TextDecoder();
  let buffer = "";

  let model = undefined;
  let threadId = undefined;
  let started = false;
  let stopped = false;

  const fail = (error) => {
    if (stopped) return;
    stopped = true;
    reader.cancel().catch(() => {});
    onStreamError(error);
  };
  const complete = (id) => {
    if (stopped) return;
    stopped = true;
    onStreamComplete(id);
  };

  return recursivelyProcessStream();
  function recursivelyProcessStream() {
    // Inner function to recursively process the stream reader
    return reader
      .read()
      .then(({ value, done }) => {
        if (done || stopped) {
          complete(threadId);
          return;
        }

        buffer += decoder.decode(value, { stream: true });
        const lines = buffer.split("\n");

        // Process all complete lines
        buffer = lines.reduce((acc, line) => {
          line = line.trim();
          if (!line || stopped) return acc;
          if (!line.startsWith("data: ")) {
            if (line.includes('"type":"invalid_request_error"')) {
              // "{"type":"error","error":{"type":"invalid_request_error","message":"messages.1.content: Input should be a valid list"}}"
              fail(line);
              return acc;
            }
            return acc;
          }
          let jsonString = line.slice(6);
          if (jsonString === "[DONE]") {
            // OpenAI last line is "data: [DONE]"
            complete();
            return acc;
          }
          let data;
          try {
            data = JSON.parse(jsonString);
          } catch (e) {
            // Unexpected JSON format. Ignore the line, but if somethings is really wrong,
            // we should anyway call onStreamComplete in the end
            // fail(`Error parsing JSON from streaming response. JSON: ${jsonString}, error: ${e}`);
            return acc;
          }

          let type = undefined;
          let content = undefined;
          let role = undefined;
          let finishReason = undefined;
          let error = undefined;

          // Detect provider
          if (providerId === "seqera") {
            type = data.type; // on_chat_model_start, on_chat_model_stream, on_chat_model_end
            content = data.content;
            model = data.metadata?.ls_model_name;
            threadId = threadId || data.thread_id;
            finishReason = data.response_metadata?.stop_reason;
            if (finishReason && finishReason !== "end_turn") {
              type = "error";
              error = `Streaming unexpectedly stopped. Reason: ${finishReason}`;
            }
          } else if (providerId === "openai" || providerId === "custom") {
            const choice = data.choices?.[0];
            if (!choice) return acc; // e.g. Azure's prompt_filter_results chunk
            content = choice.delta?.content;
            model = data.model;
            role = choice.delta?.role;
            finishReason = choice.finish_reason;
            // OpenAI doesn't define type, so we need to infer it from the other fields
            if (content) {
              type = "on_chat_model_stream";
            } else if (finishReason === "stop") {
              type = "on_chat_model_end";
            } else if (role === "assistant") {
              type = "on_chat_model_start";
            } else if (finishReason && finishReason !== "stop") {
              type = "error";
              error = `Streaming unexpectedly stopped. Reason: ${finishReason}`;
            } else {
              type = "unknown";
            }
          } else if (providerId === "anthropic") {
            type = data.type;
            if (type === "content_block_delta" && data.delta.type === "text_delta") {
              content = data.delta.text;
              type = "on_chat_model_stream";
            } else if (type === "content_block_start" && data.content_block?.type === "fallback") {
              // The model declined and another model answers from the start
              type = "restart";
            } else if (type === "message_start") {
              model = data.message.model;
              role = data.message.role;
              type = "on_chat_model_start";
            } else if (type === "message_delta" && data.delta?.stop_reason === "refusal") {
              type = "error";
              error = "The model refused the request";
            } else if (type === "message_delta" && data.delta?.stop_reason === "max_tokens") {
              console.warn("The AI summary was cut short by the output token limit");
            } else if (type === "error" || data.error) {
              type = "error";
              const err = data.error;
              error = `Streaming unexpectedly stopped. Error: ${typeof err === "object" ? `${err.type}: ${err.message}` : err}`;
            }
          }

          // Handle different event types
          switch (type) {
            case "on_chat_model_start":
              started = true;
              onStreamStart(model);
              break;
            case "on_chat_model_stream":
              if (!started) {
                started = true;
                onStreamStart(model);
              }
              if (content) onStreamNewToken(content);
              break;
            case "on_chat_model_end":
              complete(threadId);
              return acc;
            case "restart":
              onStreamRestart();
              break;
            case "error":
              fail(error);
              break;
          }
          return acc;
        }, "");

        return recursivelyProcessStream();
      })
      .catch((error) => fail(error));
  }
}

function deanonymizeSampleNames(text) {
  // Convert pseudonyms back to original sample names in the text.
  // Only applies when anonymization is enabled and pseudonym map exists
  if (!aiPseudonymMap) return text;
  if (!getStoredSampleAnonymizationEnabled()) return text;

  // Create reverse mapping from pseudonym to original name
  const reverseMap = Object.fromEntries(
    Object.entries(aiPseudonymMap).map(([original, pseudonym]) => [pseudonym, original]),
  );

  // Replace pseudonyms with original names, being careful to only replace whole words
  // and preserve the directive syntax
  for (const [pseudonym, original] of Object.entries(reverseMap)) {
    // Look for pseudonym in :sample[SAMPLE_1]{.text-*} directives
    text = text.replace(
      new RegExp(`:sample\\[${escapeRegExp(pseudonym)}\\](\\{[^}]+\\})`, "g"),
      `:sample[${original}]$1`,
    );

    // Look for standalone pseudonyms (not in directives)
    text = text.replace(new RegExp(`\\b${escapeRegExp(pseudonym)}\\b`, "g"), original);
  }

  return text;
}

// Helper function to escape special characters in string for use in RegExp
function escapeRegExp(string) {
  return string.replace(/[.*+?^${}()|[\]\\]/g, "\\$&");
}

window.markdownToHtml = function (text) {
  if (!text) return "";

  text = deanonymizeSampleNames(text);

  // Markdown first, so that code spans escape their own angle brackets and "`x < 5`"
  // does not come out double-escaped.
  try {
    let converter = new showdown.Converter({
      literalMidWordUnderscores: true, // Prevents interpretation of underscores within words
    });
    text = converter.makeHtml(text);
  } catch (e) {
    // Fall through and sanitise the unconverted text
  }

  // The text can carry sample names straight from the analysed files, so a crafted name
  // could otherwise inject markup into the report. Default profile: ordinary formatting
  // and links survive, scripts, event handlers and javascript: URLs do not.
  // The markdown -> sanitise -> directives order matters, and this function is forked
  // into multiqc/templates/original/assets/js/ai-helpers.js - keep the two in step.
  text = DOMPurify.sanitize(text);

  // Directives last: this is our own markup, and the captured text is already
  // sanitised, so re-inserting it here is safe. Do not move this above the sanitise.
  // :span[text]{.text-color} -> <span class="text-color">... (preserving underscores)
  text = text.replace(/:span\[([^\]]+?)\]\{\.text-(green|red|yellow)\}/g, (match, p1, p2) => {
    return `<span class="text-${p2}">${p1}</span>`;
  });

  // :sample[text]{.text-color} -> <sample... (preserving underscores)
  text = text.replace(/:sample\[([^\]]+?)\]\{\.text-(green|red|yellow)\}/g, (match, p1, p2) => {
    return `<sample data-bs-toggle="tooltip" title="Click to highlight in the report" class="text-${p2}">${p1}</sample>`;
  });

  return text;
};

const missingPromptFallback = "Analyze the supplied MultiQC data and summarize important quality-control findings.";
const reportPrompts = typeof aiPrompts === "undefined" ? {} : aiPrompts;

window.systemPromptReportShort = reportPrompts.short || missingPromptFallback;
window.systemPromptReportFull = reportPrompts.full || missingPromptFallback;
window.systemPromptPlot = reportPrompts.section || missingPromptFallback;
window.aiSummaryFull = Boolean(reportPrompts.full_summary);
