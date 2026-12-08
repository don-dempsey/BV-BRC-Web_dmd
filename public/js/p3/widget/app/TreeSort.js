define([
   'dojo/_base/declare', 'dojo/_base/lang', 'dojo/_base/Deferred',
   'dojo/on', 'dojo/query', 'dojo/dom-class', 'dojo/dom-construct', 'dojo/dom-style', 'dojo/topic',
   './AppBase', 'dijit/form/CheckBox', 'dijit/Dialog', 'dijit/Tooltip',
   'dojo/text!./templates/TreeSort.html', 'dijit/form/Form',
   '../../util/PathJoin', '../../WorkspaceManager'
], function (
   declare, lang, Deferred,
   on, query, domClass, domConstruct, domStyle, Topic,
   AppBase, Checkbox, Dialog, Tooltip,
   Template, FormMixin, PathJoin, WorkspaceManager

) {

   const FluSegments = ["PB2", "PB1", "PA", "HA", "NP", "NA", "MP", "NS"];


   // TODO: This could be expanded to include other segmented viruses.
   const SegmentedViruses = {
      influenza: {
         segments: [
            { name: "PB2", isDefault: false },
            { name: "PB1", isDefault: false },
            { name: "PA", isDefault: false },
            { name: "HA", isDefault: true },
            { name: "NP", isDefault: false },
            { name: "NA", isDefault: false },
            { name: "MP", isDefault: false },
            { name: "NS", isDefault: false }
         ]
      }
   }

   // The result status of FASTA validation.
   const FastaStatus = Object.freeze({

      // The only successful validation status. Most of the expected number of isolates are valid.
      FASTA_IS_VALID: "FASTA_IS_VALID",

      // Not yet validated (the default status)
      NOT_YET_VALIDATED: "NOT_YET_VALIDATED",

      //--------------------------------------------------------------------------------
      // Failed validation states
      //--------------------------------------------------------------------------------

      EMPTY_FASTA: "EMPTY_FASTA",

      // Given the number of sequences and segments, the number of valid identifiers is fewer than expected.
      FEWER_ISOLATES_THAN_EXPECTED: "FEWER_ISOLATES_THAN_EXPECTED",

      // Identifier parsing error: The calculated identifier is only part of the actual identifier and isn't unique.
      IDS_WITH_DUPLICATE_SEGMENTS: "IDS_WITH_DUPLICATE_SEGMENTS",

      // Identifiers with invalid characters (for example, colons, parentheses, or commas) that FastTree can't handle.
      IDS_WITH_INVALID_CHARACTERS: "IDS_WITH_INVALID_CHARACTERS",

      // Identifier parsing error: Many of the identifiers only had a sequence for a single segment, so
      // we probably included too much text in the calculated identifier.
      IDS_WITH_ONE_SEGMENT: "IDS_WITH_ONE_SEGMENT",

      IDS_WITH_TOO_FEW_SEGMENTS: "IDS_WITH_TOO_FEW_SEGMENTS",

      // Not enough isolates for an analysis (minimum = 10)
      NOT_ENOUGH_ISOLATES_FOR_ANALYSIS: "NOT_ENOUGH_ISOLATES_FOR_ANALYSIS",

      // No valid isolates were found.
      NO_VALID_ISOLATES: "NO_VALID_ISOLATES",

      // No valid sequences were found.
      NO_VALID_SEQUENCES: "NO_VALID_SEQUENCES"
   })

   // An identifier's status when evaluated.
   const IdentifierStatus = Object.freeze({
      ID_WITH_DUPLICATE_SEGMENTS: "ID_WITH_DUPLICATE_SEGMENTS",
      ID_WITH_INVALID_CHARACTERS: "ID_WITH_INVALID_CHARACTERS",
      ID_WITH_NOT_ENOUGH_SEGMENTS: "ID_WITH_NOT_ENOUGH_SEGMENTS",
      ID_WITH_ONE_SEGMENT: "ID_WITH_ONE_SEGMENT",
      ID_WITH_SPACES: "ID_WITH_SPACES",
      VALID_ID: "VALID_ID"
   })

   const IdentifierType = Object.freeze({

      // A GISAID identifier that starts with "EPI_ISL_" followed by one or more digits.
      EPI_ISL: "EPI_ISL",

      // Everything before the first space in the FASTA header.
      FastaID: "FastaID",

      // Everything before the first pipe (|) in the FASTA header.
      PrePipe: "PrePipe",

      SequenceID: "SequenceID",

      // A strain name that starts with a letter A-D followed by 3 or more fragments separated by slashes and followed by a pipe.
      StrainName: "StrainName",

      Unknown: "Unknown"
   });

   // An "enum" for inference methods
   const InferenceMethod = Object.freeze({
      Local: "local",
      MinCut: "mincut"
   })

   // Options for the inference method control.
   const InferenceMethodOptions = [
      { value: InferenceMethod.Local, label: "local (default)" },
      { value: InferenceMethod.MinCut, label: "mincut" }
   ]

   // An "enum" for input sources
   const InputSource = Object.freeze({
      FastaFileID: "fasta_file_id",
      GenomeGroup: "genome_group"
      // TODO: Other sources will be added in a future release.
   })

   // An "enum" for match types
   const MatchType = Object.freeze({
      Default: "default",
      EPI: "epi",
      Regex: "regex",
      Strain: "strain"
   });

   // An "enum" for reference tree inference.
   const RefTreeInference = Object.freeze({
      FastTree: "FastTree",
      IQTree: "IQTree"
   })

   // Options for the ref tree inference control.
   const RefTreeInferenceOptions = [
      { value: RefTreeInference.FastTree, label: `FastTree` },
      { value: RefTreeInference.IQTree, label: `IQ-Tree` }
   ]

   // A binary mask that represents segments associated with an isolate.
   const SegmentMask = Object.freeze({
      "PB2": 0b00000001,
      "PB1": 0b00000010,
      "PA":  0b00000100,
      "HA":  0b00001000,
      "NP":  0b00010000,
      "NA":  0b00100000,
      "MP":  0b01000000,
      "NS":  0b10000000
   })

   class ExampleHeader {

      // C-tor
      constructor(header_, identifierType_, validIdentifier_) {
         this.header = header_;
         this.identifierType = identifierType_;
         this.validIdentifier = validIdentifier_;
      }
   }

   class FastaValidation {

      // C-tor
      constructor() {

         // Most of these counts are populated while iterating over FASTA headers, but "expectedIsolates" is
         // calculated after all headers have been parsed.
         this.counts = {

            // The number of isolates expected based on the number of sequences and segments in the FASTA.
            expectedIsolates: 0,

            // The number of sequences with an invalid or missing date.
            invalidDates: 0,

            // The number of sequences with an invalid or missing segment.
            invalidSegments: 0,

            // The total number of invalid sequences (headers) in the FASTA.
            invalidSequences: 0,

            // The total number of sequences (headers) in the FASTA.
            totalSequences: 0,

            // The total number of valid sequences (headers) in the FASTA.
            validSequences: 0
         }

         // This will be populated after isolate maps have been evaluated.
         this.evaluation = null;

         this.exampleHeaders = new Map();

         // The identifier type of the isolate map with the best evaluation.
         this.identifierType = IdentifierType.Unknown;

         // This is populated based on the isolate map with the best evaluation.
         this.isValid = false;

         // What populates these?
         this.errors = [];
         this.messages = [];

         // Invalid isolates at or below this number will be ignored. This is determined by the
         // number of expected isolates in the FASTA and the "FASTA error threshold" setting.
         this.maxInvalidIsolates = 0;

         // The number of correct/valid isolates must be greater than or equal to this number. This is
         // determined by the number of expected isolates in the FASTA and the "FASTA error threshold" setting.
         this.minimumValidIsolates = 0;

         // The match type is used by TreeSort to determine the regex used to find identifiers in the FASTA.
         // It also determines how the regex attribute is populated.
         this.matchType = MatchType.Default;
         this.regex = null;

         // All segment names found in the FASTA headers.
         this.segments = new Map();

         this.status = FastaStatus.NOT_YET_VALIDATED;
      }

      // Add what will be a single instance with this identifier type.
      addExampleHeader(header_, identifierType_, validIdentifier_) {

         if (!header_ || !identifierType_ || !validIdentifier_) { return; }
         if (this.exampleHeaders.has(identifierType_)) { return; }

         this.exampleHeaders.set(identifierType_, new ExampleHeader(header_, identifierType_, validIdentifier_));
      }
   }

   // The result of evaluating a non-empty isolate map with a specific identifier type.
   class IdentifierEvaluation {

      constructor(identifierType_) {

         // Identifiers with a sequence for all segments found in the FASTA file.
         this.correctSegments = 0;

         // The ratio of correct/valid isolates to the expected isolate count.
         this.correctVsExpected = 0.0;

         // Identifiers with multiple sequences for the same segment(s).
         this.duplicateSegments = 0;

         // Some example identifiers.
         this.exampleIdentifiers = new Map();

         // Identifiers that have invalid characters.
         this.idsWithInvalidCharacters = 0;

         // Identifiers that contain spaces.
         this.idsWithSpaces = 0;

         // Identifiers that don't have a sequence for all segments found in the FASTA file.
         this.notEnoughSegments = 0;

         // Identifiers that only have a sequence for a single segment.
         this.onlyOneSegment = 0;

         this.identifierType = identifierType_ || IdentifierType.Unknown;
         this.isValid = false;
         this.status = FastaStatus.NOT_YET_VALIDATED;

         // Testing an idea...
         this.segmentBins = new Map();
      }
   }


   return declare([AppBase], {

      //----------------------------------------------------------------------------------------------------------------------------
      // Application settings
      //----------------------------------------------------------------------------------------------------------------------------
      appBaseURL: "TreeSort",
      applicationDescription: "The TreeSort tool infers both recent and ancestral reassortment events along the branches of a phylogenetic " +
         "tree of a fixed genomic segment. It uses a statistical hypothesis testing framework to identify branches where reassortment with " +
         "other segments has occurred and reports these events.",
      applicationHelp: "quick_references/services/treesort_service.html",
      applicationLabel: "TreeSort",
      applicationName: "TreeSort",
      baseClass: "TreeSort",
      defaultPath: "",
      demo: false,
      form_flag: false, // This is something related to intakeRerunForm
      pageTitle: "TreeSort Service | BV-BRC",
      requireAuth: true,
      templateString: Template,
      tutorialLink: "tutorial/treesort/treesort.html",
      videoLink: "",

      // An example FASTA header and highlighted identifier for every match type that found an identifier in the FASTA headers.
      matchTypeExamples: {},

      // Settings and constants used by FASTA file validation.
      settings: {

         // When considering edge cases after parsing the FASTA for isolate names, this threshold determines
         // whether to attribute discrepancies to (minor) user error or a (serious) parsing error.
         // Note that this value's range is [0.0, 1.0]
         FASTA_ERROR_THRESHOLD: 0.9,

         // The maximum number of FASTA errors or warnings to display.
         MAX_FASTA_MESSAGES_TO_DISPLAY: 10,

         // The minimum number of isolates required to run TreeSort.
         MIN_ISOLATE_COUNT: 10
      },

      // JavaScript regular expressions used for FASTA header validation.
      REGEX_JS: {

         BV_BRC_SEQUENCE_ID: /(\d+(?:\.\d+)?)\.con\.\d+/, // TODO: test this!!!

         // Either 1) a date with a 4 digit year and 1 or 2 digit month and day or 2) a 4 digit year.
         DATE: /\|\s*((?:[0-9]{1,2}-[0-9]{1,2}-(?:[0-9]{4}|[0-9]{2})|(?:[0-9]{4}|[0-9]{2})-[0-9]{1,2}-[0-9]{1,2}|[0-9]{4}))/,

         // An identifier after the > and before whitespace (a correctly-formatted FASTA header).
         // NOTE: I think this corresponds to TreeSort's default match type.
         FASTA_ID: /^>([^|\s]+)/,

         // A GISAID identifier that starts with "EPI_ISL_" followed by one or more digits. This corresponds to
         // TreeSort's "epi" match type.
         EPI_ISL: /EPI_ISL_\d+/i,

         // FastTree doesn't support these characters in a FASTA header identifier.
         INVALID_IDENTIFIER_CHARACTERS: /[:\(\),]/,  // /[:,()]/.test("hello, world");

         // An identifier that includes everything before the first | or whitespace.
         PRE_PIPE_ID: /^>([^|\s]+)/,

         // The segment name within pipes
         SEGMENT: /\|\s*([A-Za-z]{2}[0-9]?)\s*\|/,

         // An identifier that starts with a letter A-D followed by 3 or more fragments separated by slashes and followed by a pipe.
         // Note that this whitespace in the strain name should be detected but not allowed.
         STRAIN_NAME_ID: /([A-D](?:\/[^/|]+){3,})(?=\|)/i
      },

      // Python regular expressions sent to TreeSort that correspond to the JavaScript regular expressions.
      REGEX_PYTHON: {

         BV_BRC_SEQUENCE_ID: /(\d+(?:\.\d+)?)\.con\.\d+/,

         // An identifier that includes everything before the first |.
         PRE_PIPE_ID: /^([^|\s]+)/
      },

      // The results of validating the FASTA input file.
      fastaValidation: null,

      // Certain controls aren't validated after resetting the form or populating from job data.
      validationContext: {

         // The number of controls that are required and default to an empty value.
         controlCount: 4,

         // Should we skip validation of these controls?
         isSuspended: false,

         // The number of controls that haven't been processed to skip validation. When skipping validation, this count is initially set to
         // "controlCount" and decremented every time a control is skipped. When the value is < 1, isSuspended is set to false.
         unprocessed: 0
      },

      // TODO: A future version can use this variable to lookup different segments in the SegmentedViruses JSON.
      virusTaxon: "influenza",

      // This is set by createSegmentControls().
      defaultRefSegment: null,

      displayDefaults: true,

      //----------------------------------------------------------------------------------------------------------------------------
      // Data
      //----------------------------------------------------------------------------------------------------------------------------
      inputSource: InputSource.FastaFileID, // The default input source

      // Keep track of which controls are required based on the dojo/dijit control "required" property.
      requiredControls: [],

      //----------------------------------------------------------------------------------------------------------------------------
      // References to HTML elements/controls
      //----------------------------------------------------------------------------------------------------------------------------

      // The "advanced options" container and control.
      advancedOptionsContainerEl: null,
      advancedOptionsControlEl: null,

      cladesPathEl: null,
      deviationEl: null,
      equalRatesEl: null,

      // FASTA file ID elements
      fastaFileIdEl: null,
      fastaFileIdPanelEl: null,
      fastaFileIdMessageEl: null,

      // A panel that displays the summary of FASTA validation.
      fastaValidationPanelEl: null,

      // Inference method elements
      inferenceMethodEl: null,
      inferenceMethodMessageEl: null,

      // Match regex elements
      matchRegexEl: null,
      //matchRegexContainerEl: null,

      // Match type element
      matchTypeEl: null,

      // "No collapse" element
      noCollapseEl: null,

      // Output filename element
      outputFileEl: null,
      outputFileMessageEl: null,

      // Output path element
      outputPathEl: null,
      outputPathMessageEl: null,

      // P-value elements
      pValueEl: null,
      pValueMessageEl: null,

      // Reference segment element
      refSegmentEl: null,
      refSegmentMessageEl: null,

      // Reference tree inference element
      refTreeInferenceEl: null,

      // Segments elements
      segmentsContainerEl: null,
      segmentsMessageEl: null,

      // The segment checkbox elements.
      segmentCheckboxes: [],


      // Dynamically generate segment controls and add them to the page.
      createSegmentControls: function () {

         // Validate the reference to the container element.
         if (!this.segmentsContainerEl) { throw new Error("Invalid segments container element"); }

         const segments = SegmentedViruses[this.virusTaxon].segments;
         if (!segments) { throw new Error("Invalid virus segment data"); }

         this.segmentCheckboxes = [];

         segments.forEach((segment_, index_) => {

            // If this is the default segment, set the corresponding member attribute.
            if (segment_.isDefault) { this.defaultRefSegment = segment_.name; }

            const segmentControl = document.createElement("div");
            segmentControl.className = "treesort--segment-control";
            segmentControl.setAttribute("data-index", `${index_}`);

            // Create a checkbox for a segment and add its DOM element to the page.
            const checkbox = new Checkbox({
               id: `segmentCheckbox_${index_}`,
               name: segment_.name,
               checked: true,
               onClick: this.handleSegmentChange.bind(this),
               value: segment_.name
            })

            // Add the index as a custom attribute on the Checkbox's DOM element.
            checkbox.domNode.setAttribute("data-index", `${index_}`);

            // Add the checkbox to the control.
            segmentControl.appendChild(checkbox.domNode);

            // Initialize the checkbox dijit widget.
            checkbox.startup();

            // Add the widget to the array of segment checkbox references.
            this.segmentCheckboxes.push(checkbox);

            // Create a label element and add it to the page.
            const label = document.createElement("label");
            label.setAttribute("for", `segmentCheckbox_${index_}`);
            label.innerHTML = segment_.name;

            // Add the label to the control.
            segmentControl.appendChild(label);

            // Add the control to the parent container.
            this.segmentsContainerEl.appendChild(segmentControl);
         })
      },


      // Create a summary of FASTA file validation.
      createSummary() {

         // Provide an alias for the evaluation for easier reading.
         const evaluation = this.fastaValidation.evaluation;

         let statusMessage = "";

         switch (this.fastaValidation.status) {

            case FastaStatus.EMPTY_FASTA:
               statusMessage = "The FASTA file is empty."
               break;

            case FastaStatus.FASTA_IS_VALID:
               statusMessage = ""; //"The FASTA file was successfully validated";
               break;

            case FastaStatus.FEWER_ISOLATES_THAN_EXPECTED:
               statusMessage = "The number of valid isolates is fewer than expected given the number of sequences and segments";
               break;

            // Identifier parsing error: What it thinks is the identifier is only part of it and isn't unique.
            case FastaStatus.IDS_WITH_DUPLICATE_SEGMENTS:
               statusMessage = `There was a problem parsing the identifiers in the FASTA headers: It appears that not enough text was included in the
                  selected identifiers, so sequences whose actual identifiers are similar will appear to have multiple sequences for the same identifier and segment.
                  For example: If a FASTA file contains HA and NA sequences for isolates "A/New York/1989" and "A/New Jersey/1942" (4 sequences total), "A/New" will be
                  interpreted as the identifier with 2 HA sequences and 2 NA sequences.`;
               break;

            case FastaStatus.IDS_WITH_INVALID_CHARACTERS:
               statusMessage = `Isolate identifiers contained invalid characters: ":", ",", "(", or ")".`
               break;

            // Strain name parsing error: We probably used too much of the header as the strain name.
            case FastaStatus.IDS_WITH_ONE_SEGMENT:
               let percent = Math.floor(this.settings.FASTA_ERROR_THRESHOLD * 100);
               statusMessage += `Since less than ${percent}% of the identifiers had sequences for all segments, there might have been a problem
                  parsing the identifiers in the FASTA headers.`
               break;

            // Not enough identifiers for an analysis.
            case FastaStatus.NOT_ENOUGH_ISOLATES_FOR_ANALYSIS:
               statusMessage = `TreeSort requires at least ${this.settings.MIN_ISOLATE_COUNT} isolates for analysis, but `;
               if (this.fastaValidation.evaluation.correctSegments === 0) {
                  statusMessage += "no valid isolates were found.";
               } else if (this.fastaValidation.evaluation.correctSegments === 1) {
                  statusMessage += `only 1 valid isolate was found.`
               } else {
                  statusMessage += `only ${this.fastaValidation.evaluation.correctSegments} valid isolates were found.`
               }
               break;

            case FastaStatus.NO_VALID_ISOLATES:
               statusMessage = "No valid isolates were found."
               break;

            case FastaStatus.NO_VALID_SEQUENCES:
               statusMessage = "No valid sequences were found."
               break;

            case FastaStatus.NOT_YET_VALIDATED:
               statusMessage = "Error: The FASTA file has not yet been evaluated.";

            default:
               console.log(`TODO: add a case for status ${this.fastaValidation.status}`)
               statusMessage = "An unknown error occurred."
         }

         if (!evaluation) {
            return `<div class="treesort--validation-summary">
               <div class="treesort--validation-title treesort--error">Your FASTA file cannot be processed</div>
               <div class="treesort--validation-description">${statusMessage}</div>
            </div>`
         }

         let html = "";
         let invalidPercentage = NaN;
         let message = null;

         // A summary of results that will be formatted as bullet points.
         let summary = [];

         //------------------------------------------------------------------------------------------------------------------------------------------
         // The number of valid isolates found in the file.
         //------------------------------------------------------------------------------------------------------------------------------------------
         if (evaluation.correctSegments === 1) {
            summary.push("Only 1 valid isolate was found");
         } else if (evaluation.correctSegments > 1) {
            summary.push(`${evaluation.correctSegments.toLocaleString("en-US")} valid isolates were found`);
         }

         // If counts of invalid sequences exceed this threshold, we will consider it an error.
         const errorThreshold = (1 - this.settings.FASTA_ERROR_THRESHOLD) * this.fastaValidation.counts.totalSequences;

         if (this.fastaValidation.counts.invalidDates > errorThreshold) {
            invalidPercentage = Math.floor(this.fastaValidation.counts.invalidDates / this.fastaValidation.counts.totalSequences) * 100;
            if (invalidPercentage > 0) {
               summary.push(`${invalidPercentage}% of sequences had missing or invalid dates.`);
            }
         }

         if (this.fastaValidation.counts.invalidSegments > errorThreshold) {
            invalidPercentage = Math.floor(this.fastaValidation.counts.invalidSegments / this.fastaValidation.counts.totalSequences) * 100;
            if (invalidPercentage > 0) {
               summary.push(`${invalidPercentage}% of sequences had missing or invalid segments.`);
            }
         }

         //------------------------------------------------------------------------------------------------------------------------------------------
         // If an identifier type was found, mention it in the summary.
         //------------------------------------------------------------------------------------------------------------------------------------------
         if (this.fastaValidation.identifierType && evaluation.correctSegments > 0) {

            // Highlight the identifier in the header it came from.
            let exampleHeader = this.formatExampleHeader(this.fastaValidation.identifierType);

            let idDescription = null;

            switch (this.fastaValidation.identifierType) {
               case IdentifierType.EPI_ISL:
                  idDescription = "GISAID (EPI_ISL_XXX) identifiers";
                  break;
               case IdentifierType.fastaID:
                  idDescription = "standard FASTA identifiers (everything to the left of the first space)";
                  break;
               case IdentifierType.PrePipe:
                  idDescription = "all text before the first pipe symbol";
                  break;
               case IdentifierType.SequenceID:
                  idDescription = "BV-BRC sequence IDs";
                  break;
               case IdentifierType.StrainName:
                  idDescription = "Influenza strain names";
                  break;
            }

            if (idDescription) {
               if (exampleHeader) { idDescription += `. ${exampleHeader}`; } // For example: <span class="treesort--fasta-header">${exampleIdentifier}</span>
               summary.push(`Isolates appear to be uniquely identified by ${idDescription}.`)
            }

         } else {
            summary.push("We were unable to find valid isolate identifiers (see issues below).")
         }

         if (this.fastaValidation.segments && this.fastaValidation.segments.size > 0) {
            let segmentList = [...this.fastaValidation.segments.keys()].join(", ");
            message = `The FASTA contains sequences for segments ${segmentList}`;
            if (evaluation.segmentBins.size > 1) {
               message += ` but not all isolates have sequences for the same segments`;
            }
            summary.push(message);
         }

         // The expected number of isolates
         if (evaluation.correctSegments < this.fastaValidation.counts.expectedIsolates) {
            summary.push(`Note: ${this.fastaValidation.counts.expectedIsolates.toLocaleString("en-US")} isolates were expected based on the total number of
               sequences (${this.fastaValidation.counts.totalSequences}) and segments (${this.fastaValidation.segments.size}).`);
         }

         // Convert the summary array to an unordered list.
         if (summary.length > 0) {
            html += `<ul class=\"treesort--validation-list\">${summary.map(item => `<li>${item}</li>`).join("")}</ul>`;
         }


         //------------------------------------------------------------------------------------------------------------------------------------------
         // The list of issues
         //------------------------------------------------------------------------------------------------------------------------------------------
         let example = null;
         let issues = []
         let intro = "";

         if (evaluation.idsWithInvalidCharacters > 0) {

            // Is there an example identifier?
            example = this.getExampleIdentifier(IdentifierStatus.ID_WITH_INVALID_CHARACTERS);

            // Format an introduction about the number of related isolates.
            intro = this.formatSingularOrPlural(evaluation.idsWithInvalidCharacters, "isolates", "isolate");

            // Update the issues array.
            issues.push(`${intro} with invalid characters in the identifier (":", ",", "(", or ")").${example}`);
         }

         if (evaluation.duplicateSegments > 0) {
            example = this.getExampleIdentifier(IdentifierStatus.ID_WITH_DUPLICATE_SEGMENTS);
            intro = this.formatSingularOrPlural(evaluation.duplicateSegments, "isolates", "isolate");
            issues.push(`${intro} with multiple sequences for the same segment.${example}`);
         }

         if (evaluation.idsWithSpaces > 0) {
            example = this.getExampleIdentifier(IdentifierStatus.ID_WITH_SPACES);
            intro = this.formatSingularOrPlural(evaluation.idsWithSpaces, "isolates", "isolate");
            issues.push(`${intro} with whitespace in the identifier.${example}`);
         }

         if (evaluation.notEnoughSegments > 0) {
            example = this.getExampleIdentifier(IdentifierStatus.ID_WITH_NOT_ENOUGH_SEGMENTS);
            intro = this.formatSingularOrPlural(evaluation.notEnoughSegments, "isolates", "isolate");
            issues.push(`${intro} missing sequences for some of the segments.${example}`);
         }

         if (evaluation.onlyOneSegment > 0) {
            example = this.getExampleIdentifier(IdentifierStatus.ID_WITH_ONE_SEGMENT);
            intro = this.formatSingularOrPlural(evaluation.onlyOneSegment, "isolates", "isolate");
            issues.push(`${intro} with a sequence for a single segment (TODO: include a helpful suggestions here).${example}`);
         }

         if (evaluation.segmentBins.size > 1) {
            issues.push(`Not all isolates have sequences for the same segments, and there are ${evaluation.segmentBins.size} different combinations of segment sequences.`);
         }

         console.log("issues = ", issues)

         // Add the issue list items to as an unordered list.
         if (issues.length > 0) {
            html += `<div class="treesort--potential-issues">Potential issues</div>` +
               `<ul class=\"treesort--validation-list\">${issues.map(item => `<li>${item}</li>`).join("")}</ul>`;
         }

         if (this.fastaValidation.isValid) {

            let issueStatement = "";
            if (issues.length === 1) {
               issueStatement = " with one potential issue";
            } else if (issues.length > 1) {
               issueStatement = ` with ${issues.length} potential issues`
            }

            return `<div class="treesort--validation-summary">
               <div class="treesort--validation-title treesort--success">Your FASTA file was successfully validated${issueStatement}</div>
               <div class="treesort--validation-description">${statusMessage}</div>
               ${html}
            </div>`;

         } else {

            return `<div class="treesort--validation-summary">
               <div class="treesort--validation-title treesort--error">Your FASTA file cannot be processed</div>
               <div class="treesort--validation-description">${statusMessage}</div>
               ${html}
            </div>`
         }
      },

      /*
      // Create a validation summary for a successfully validated FASTA file.
      createValidFastaSummary() {

         // The number of segments found in the file.
         const segmentCount = this.fastaValidation.segments.size;

         // Format the segments as a delimited list.
         let segmentList = "";
         for (const segment_ in this.fastaValidation.segments.keys()) {
            if (segmentList) { segmentList += ", "; }
            segmentList += segment_;
         }


         // TEST
         let testMessage = `valid isolates: ${this.fastaValidation.evaluation.correctSegments}\n`
            + `Isolates with: \n` +
            + `- Multiple sequences for the same segment(s): ${this.fastaValidation.evaluation.duplicateSegments}\n`
            + `- Invalid characters in the header: ${this.fastaValidation.evaluation.idsWithInvalidCharacters}\n`
            + `- Whitespace in the isolate identifier: ${this.fastaValidation.evaluation.idsWithSpaces}\n`
            + `- Don't have sequences for all segments: ${this.fastaValidation.evaluation.notEnoughSegments}\n`
            + `- Only one segment/sequence: ${this.fastaValidation.evaluation.onlyOneSegment}\n`

         console.log(testMessage)

         let ignoredIDs = "";

         if (this.fastaValidation.notEnoughSegments > 0) {

            const idText = this.fastaValidation.evaluation.notEnoughSegments === 1
               ? "1 strain/isolate"
               : `${this.fastaValidation.evaluation.notEnoughSegments} strains/isolates`

            ignoredIDs = `<div class="treesort--ignored-strains">
               Note: ${idText} didn't have sequences for all ${segmentCount} segments and will not be included in the analysis.
            </div>`;
         }

         // Populate the panel that displays an example header with the strain name highlighted.
         let example = this.matchTypeExamples[this.fastaValidation.matchType];
         let exampleHeader = "";
         let exampleHTML = "";

         if (example && example.header && example.strain) {

            // Highlight the strain name in the FASTA header.
            exampleHeader = example.header.replace(example.strain, `<span class="treesort--highlighted-text">${example.strain}</span>`);

            exampleHTML = `<div class="treesort--example-panel">
               <div class="treesort--example-message">In this example FASTA header, we found the highlighted strain/isolate name:</div>
               <pre class="treesort--example-header">>${exampleHeader}</pre>
               <div class="treesort--example-help">If this isn't correct, please contact our technical support for assistance.</div>
            </div>`;
         }

         return `<div class="treesort--validation-summary">
            <div class="treesort--validation-title treesort--success">Your FASTA file was successfully validated.</div>
            <div class="treesort--validation-description">Please make sure the following summary is what you expected:</div>
            <ul class="treesort--validation-list">
               <li>${this.fastaValidation.segments.size} segments: ${segmentList}</li>
               <li>${this.fastaValidation.evaluation.correctSegments} valid strains/isolates</li>
            </ul>
            ${ignoredIDs}
            ${exampleHTML}
         </div>`;
      },*/

      evaluateIsolateMap: function (identifierType_, isolateMap_) {

         const evaluation = new IdentifierEvaluation(identifierType_);

         if (!isolateMap_ || !(isolateMap_ instanceof Map) || isolateMap_.size < 1) {
            evaluation.status = FastaStatus.NO_VALID_ISOLATES;
            return evaluation;
         }

         // The total number of distinct segments found in the FASTA file.
         const segmentCount = this.fastaValidation.segments.size;

         // Assess the contents of the isolate map.
         for (const [identifier, idSegments] of isolateMap_.entries()) {

            if (!idSegments || idSegments.size < 1) { continue; }

            // If the identifier has whitespace in it, it's invalid.
            if (identifier.indexOf(" ") >= 0) {
               evaluation.idsWithSpaces += 1;
               if (!evaluation.exampleIdentifiers.has(IdentifierStatus.ID_WITH_SPACES)) {
                  evaluation.exampleIdentifiers.set(IdentifierStatus.ID_WITH_SPACES, identifier);
               }
            }

            if (this.REGEX_JS.INVALID_IDENTIFIER_CHARACTERS.test(identifier)) {
               evaluation.idsWithInvalidCharacters += 1;
               if (!evaluation.exampleIdentifiers.has(IdentifierStatus.ID_WITH_INVALID_CHARACTERS)) {
                  evaluation.exampleIdentifiers.set(IdentifierStatus.ID_WITH_INVALID_CHARACTERS, identifier);
               }
            }

            // Every identifier should have exactly one sequence per segment.
            // NOTE: This becomes complicated when all isolates don't have sequences for every segment.
            let sequenceCount = [...idSegments.values()].reduce((total, value) => total + value, 0);

            if (sequenceCount == 0) {
               // NOTE: this is actually an error.
               continue;

            } else if (sequenceCount === 1) {
               evaluation.onlyOneSegment += 1;
               if (!evaluation.exampleIdentifiers.has(IdentifierStatus.ID_WITH_ONE_SEGMENT)) {
                  evaluation.exampleIdentifiers.set(IdentifierStatus.ID_WITH_ONE_SEGMENT, identifier);
               }

            } else if (sequenceCount < segmentCount) {
               // NOTE: This might be a bad idea if every isolate doesn't have a sequence for every segment found in the FASTA file!
               evaluation.notEnoughSegments += 1;
               if (!evaluation.exampleIdentifiers.has(IdentifierStatus.ID_WITH_NOT_ENOUGH_SEGMENTS)) {
                  evaluation.exampleIdentifiers.set(IdentifierStatus.ID_WITH_NOT_ENOUGH_SEGMENTS, identifier);
               }

            } else if (sequenceCount > segmentCount) {
               // NOTE: This might be a bad idea if isolates don't have a sequence for every segment found in the FASTA file!
               evaluation.duplicateSegments += 1;
               if (!evaluation.exampleIdentifiers.has(IdentifierStatus.ID_WITH_DUPLICATE_SEGMENTS)) {
                  evaluation.exampleIdentifiers.set(IdentifierStatus.ID_WITH_DUPLICATE_SEGMENTS, identifier);
               }

            } else if (sequenceCount === segmentCount) {
               evaluation.correctSegments += 1;
               if (!evaluation.exampleIdentifiers.has(IdentifierStatus.VALID_ID)) {

                  let example = identifier;

                  // Since we're only using the genome ID from a BV-BRC sequence ID as the identifier, include ".con.00001"
                  // at the end so it looks like a valid sequence ID.
                  if (identifierType_ === IdentifierType.SequenceID) {
                     example += ".con.00001";
                  }

                  evaluation.exampleIdentifiers.set(IdentifierStatus.VALID_ID, example);
               }
            }

            //---------------------------------------------------------------------------------------------------------------
            // Encode the isolate's segments as an 8 digit binary number so we can keep track
            // of what combinations of segments can be found in this isolate map.
            //---------------------------------------------------------------------------------------------------------------

            // Create a composite binary value that represents which segments the identifier has a sequence for.
            let segmentKey = 0b00000000;

            for (const segment of idSegments.keys()) {
               const segmentMask = SegmentMask[segment];
               segmentKey = segmentKey | segmentMask;
            }

            let keyCount = evaluation.segmentBins.get(segmentKey);
            if (!keyCount) { keyCount = 0; }
            evaluation.segmentBins.set(segmentKey, keyCount + 1);
         }

         // The ratio of correct/valid isolates to the expected isolate count.
         evaluation.correctVsExpected = evaluation.correctSegments / this.fastaValidation.counts.expectedIsolates;

         if (evaluation.correctSegments === 0) {

            // No valid isolates were found
            evaluation.status = FastaStatus.NO_VALID_ISOLATES;

         } else if (evaluation.correctSegments < this.settings.MIN_ISOLATE_COUNT) {

            // Not enough isolates for an analysis.
            evaluation.status = FastaStatus.NOT_ENOUGH_ISOLATES_FOR_ANALYSIS;

         } else if (evaluation.correctSegments < this.fastaValidation.minimumValidIsolates) {

            // Why do we have fewer than expected valid names?
            if (evaluation.onlyOneSegment > this.fastaValidation.maxInvalidIsolates) {

               // Identifier parsing error: Many of the isolates only had a sequence for a single segment, so
               // we probably included too much text in the calculated strain name.
               evaluation.status = FastaStatus.IDS_WITH_ONE_SEGMENT;

            } else if (evaluation.duplicateSegments > this.fastaValidation.maxInvalidIsolates) {

               // Identifier parsing error: Many of the isolates have duplicate segments.
               evaluation.status = FastaStatus.IDS_WITH_DUPLICATE_SEGMENTS;

            } else if (evaluation.notEnoughSegments > this.fastaValidation.maxInvalidIsolates) {

               // Identifier parsing error: we used too much of the header as the identifier.
               evaluation.status = FastaStatus.IDS_WITH_TOO_FEW_SEGMENTS;

            } else if (evaluation.idsWithInvalidCharacters > this.fastaValidation.maxInvalidIsolates) {

               // Identifier parsing error: Many of the isolates have invalid characters in their identifiers.
               evaluation.status = FastaStatus.IDS_WITH_INVALID_CHARACTERS;

            } else {

               // Probably some other parsing error.
               evaluation.status = FastaStatus.FEWER_ISOLATES_THAN_EXPECTED;
            }

         } else {

            // There are at least the minimum number of valid isolates (as compared to the expected number).
            evaluation.status = FastaStatus.FASTA_IS_VALID;
            evaluation.isValid = true;
         }

         return evaluation;
      },

      // Evaluate the isolate maps to determine which one is the best match for the FASTA file.
      findBestIsolateMap: function (isolateMaps_) {

         if (!isolateMaps_ || isolateMaps_.length < 1) {
            throw new Error("Invalid isolate maps");
         }

         let evaluation;
         let isolateMap;

         // If we find identifiers that start with "EPI_ISL_", it's unlikely that a different identifier was used.
         // We can immediately return the evaluation if any such isolates were found.
         isolateMap = isolateMaps_.get(IdentifierType.EPI_ISL);
         if (isolateMap && (isolateMap instanceof Map) && isolateMap.size > 0) {
            return this.evaluateIsolateMap(IdentifierType.EPI_ISL, isolateMap);
         }

         // If we find identifiers that start with a BV-BRC sequence ID, it's unlikely that a different
         // identifier was used. We can immediately return the evaluation if any such isolates were found.
         isolateMap = isolateMaps_.get(IdentifierType.SequenceID);
         if (isolateMap && (isolateMap instanceof Map) && isolateMap.size > 0) {
            return this.evaluateIsolateMap(IdentifierType.SequenceID, isolateMap);
         }

         // If we find identifiers that have the standard Influenza strain name format, it's unlikely that a different
         // identifier was used. We can immediately return the evaluation if any such isolates were found.
         isolateMap = isolateMaps_.get(IdentifierType.StrainName);
         if (isolateMap && (isolateMap instanceof Map) && isolateMap.size > 0) {
            return this.evaluateIsolateMap(IdentifierType.StrainName, isolateMap);
         }

         // TODO: Should we evaluate these last 2 types and compare before determining which one to return?

         // If the "pre-pipe" isolates have a successful evaluation, return it now.
         isolateMap = isolateMaps_.get(IdentifierType.PrePipe);
         if (isolateMap && (isolateMap instanceof Map) && isolateMap.size > 0) {
            evaluation = this.evaluateIsolateMap(IdentifierType.PrePipe, isolateMap);
            if (evaluation.isValid && evaluation.status === FastaStatus.FASTA_IS_VALID) {
               return evaluation;
            }
         }

         isolateMap = isolateMaps_.get(IdentifierType.FastaID);
         if (isolateMap && (isolateMap instanceof Map)) {
            evaluation = this.evaluateIsolateMap(IdentifierType.FastaID, isolateMap);
         }

         return evaluation;
      },

      // Highlight the identifier in the header where it was found.
      formatExampleHeader(identifierType_) {

         if (!identifierType_) { return ""; }

         const example = this.fastaValidation.exampleHeaders.get(identifierType_);
         if (!example) { return ""; }

         // Highlight the identifier in the FASTA header.
         exampleHeader = example.header.replace(example.validIdentifier, `<span class="treesort--highlighted-text">${example.validIdentifier}</span>`);

         return `<div class="treesort--example-panel">
            <div class="treesort--example-message">In this example FASTA header, we found the highlighted identifier:</div>
            <pre class="treesort--example-header">${exampleHeader}</pre>
            <div class="treesort--example-help">If this isn't correct, please contact our technical support for assistance.</div>
         </div>`;
      },

      formatSingularOrPlural: function (numericValue_, pluralWord_, singularWord_) {
         if (numericValue_ === 0) {
            return `No ${pluralWord_}`;
         } else if (numericValue_ === 1) {
            return `One ${singularWord_}`;
         } else {
            return `${numericValue_.toLocaleString("en-US")} ${pluralWord_}`;
         }
      },

      getExampleIdentifier: function (status_) {

         if (!this.fastaValidation.evaluation || !this.fastaValidation.evaluation.exampleIdentifiers) { return ""; }

         let example = this.fastaValidation.evaluation.exampleIdentifiers.get(status_);
         if (!example) { return ""; }

         return ` Example: <span class="treesort--fasta-header">${example}</span>`;
      },

      // Iterate over the virus taxon's segments to create list options.
      getSegmentOptions: function () {

         const segments = SegmentedViruses[this.virusTaxon].segments;
         if (!segments) { throw new Error("Invalid virus segment data"); }

         return segments.map((segment_) => {
            let label = segment_.name;
            if (segment_.isDefault) { label += " (default) "; }
            return {label: label, value: segment_.name};
         });
      },

      getValues: function () {

         let cladesPath = this.cladesPathEl.get("value");
         let deviation = this.deviationEl.get("value");
         let equalRates = this.equalRatesEl.get("checked");
         let inferenceMethod = this.inferenceMethodEl.get("value");
         let matchRegex = this.matchRegexEl.get("value");
         let matchType = this.matchTypeEl.get("value");
         let noCollapse = this.noCollapseEl.get("checked");
         let outputPath = this.outputPathEl.get("value");
         let outputFile = this.outputFileEl.get("value");
         let pValue = this.pValueEl.get("value");
         let refSegment = this.refSegmentEl.get("value");
         let refTreeInference = this.refTreeInferenceEl.get("value");
         let segments = "";

         // Segments
         if (this.segmentCheckboxes) {
            this.segmentCheckboxes.forEach(checkbox_ => {
               if (checkbox_.get("checked")) {
                  if (segments.length > 0) { segments += ","; }
                  segments += checkbox_.get("name");
               }
            })
         }

         let jobDescription;

         if (this.demo) {

            // Create an example job description.
            jobDescription = {
               "clades_path": "cladeInfo",
               "deviation": 2.0,
               "equal_rates": true,
               "inference_method": "local",
               "input_fasta_existing_dataset": null,
               "input_fasta_data": null,
               "input_fasta_file_id": "/testUser@bvbrc/home/TreeSort/swine_H1/swine_H1_HANA.fasta",
               "input_fasta_group_id": null,
               "input_source": "fasta_file_id",
               "match_regex": null,
               "match_type": "default",
               "no_collapse": true,
               "output_file": "annotatedTree",
               "output_path": "/testUser@bvbrc/home/TreeSort/swine_H1/output",
               "p_value": 0.001,
               "ref_segment": "HA",
               "ref_tree_inference": "FastTree",
               "segments": null
            }

         } else {

            // Create the job description JSON that will be submitted to the TreeSort service.
            jobDescription = {
               "clades_path": cladesPath,
               "deviation": deviation,
               "equal_rates": equalRates,
               "inference_method": inferenceMethod,
               "input_fasta_data": null, // TODO: Use fastaData in the future.
               "input_fasta_existing_dataset": null, // TODO: Use fastaExistingDataset in the future.
               "input_source": this.inputSource,
               "match_regex": matchRegex,
               "match_type": matchType,
               "no_collapse": noCollapse,
               "output_file": outputFile,
               "output_path": outputPath,
               "p_value": pValue,
               "ref_segment": refSegment,
               "ref_tree_inference": refTreeInference,
               "segments": segments
            };

            if (this.inputSource === InputSource.FastaFileID) {
               jobDescription["input_fasta_file_id"] =  this.fastaFileIdEl.get("value");
            } else {
               jobDescription["input_fasta_group_id"] = this.genomeGroup.get("value");
            }
         }

         if (this.validate()) { return jobDescription; }
      },

      // Handle a click event on the advanced options control.
      handleAdvancedOptionsClick() {
         this.advancedOptionsContainerEl.classList.toggle("visible");
      },

      // Handle a change to the deviation control.
      handleDeviationChange: function (value_) {

         let result = this.isDeviationValid(value_);
         if (!result.isValid) {
            this.deviationEl.set("state", "Error");
            this.deviationEl.set("message", result.errorMessage);
            this.deviationMessageEl.innerHTML = result.errorMessage;
         } else {
            // Clear any existing error status.
            this.deviationEl.set("state", "");
            this.deviationEl.set("message", "");
            this.deviationMessageEl.innerHTML = "";
         }

         // Validate all controls
         this.validate();

         return result.isValid;
      },

      // Handle a change to the FASTA file ID control.
      handleFastaFileIdChange: async function (value_) {

         // If we're suspending validation for this control, make it temporarily optional.
         if (this.validationContext.isSuspended) { this.fastaFileIdEl.set("required", false); }

         // Initialize the result
         let result = { isValid: false, errorMessage: null };

         // If no value was provided, get the value directly from the control.
         if (!value_) { value_ = this.safeTrim(this.fastaFileIdEl.get("value")); }

         // This will be displayed below the input FASTA file control.
         let summaryHTML = "";

         if (value_.length > 0) {
            if (this.fastaValidationPanelEl) {
               this.fastaValidationPanelEl.innerHTML =
               `<div class="treesort--validation-summary treesort--validating">
                  <div class="treesort--validation-title">
                     <i class="fa icon-spinner fa-spin" style="display:inline-block;"></i>
                     Validating FASTA file...
                  </div>
               </div>`;
            }

            this.submitButton.set("disabled", true);

            // Get the input FASTA file selected from the workspace.
            const fastaFile = await WorkspaceManager.getObject(value_, false);

            if (!fastaFile || !fastaFile.data || fastaFile.data.length < 1) {
               result.errorMessage = "The selected FASTA file is invalid";
               result.isValid = false;

            } else {

               // Validate the FASTA and populate this.fastaValidation with the results.
               this.validateFASTA(fastaFile.data);

               // Create a summary of the validation results.
               summaryHTML = this.createSummary();
            }

         } else {
            result.errorMessage = "Select a FASTA file";
            result.isValid = false;
         }

         // Update the FASTA file ID control's state and message based on the validation result.
         if (!result.isValid && !this.validationContext.isSuspended) {
            this.fastaFileIdEl.set("state", "Error");
            this.fastaFileIdEl.set("message", result.errorMessage);

            // Update the control as required since it has an invalid value.
            this.fastaFileIdEl.set("required", true);

         } else {
            // Clear any existing error status.
            this.fastaFileIdEl.set("state", "");
            this.fastaFileIdEl.set("message", "");

            // Make the control optional until it is assigned an invalid value.
            this.fastaFileIdEl.set("required", false);
         }

         // If the FASTA validation panel is valid, populate it with the validation summary.
         if (this.fastaValidationPanelEl) {
            this.fastaValidationPanelEl.innerHTML = summaryHTML;
         }

         // Validate all controls
         this.validate();

         // Update the validation context's "unprocessed" count.
         if (this.validationContext.isSuspended) {
            this.updateValidationContext();
         }

         // Update the control as required.
         this.fastaFileIdEl.set("required", true);

         return result.isValid;
      },

      // Handle a change to the output filename control.
      handleOutputFileChange: function (value_) {

         // If we're suspending validation for this control, make it temporarily optional.
         if (this.validationContext.isSuspended) { this.outputFileEl.set("required", false); }

         let result = this.isOutputFileValid(value_);

         if (!result.isValid && !this.validationContext.isSuspended) {
            this.outputFileEl.set("state", "Error");
            this.outputFileEl.set("message", result.errorMessage);
            this.outputFileMessageEl.innerHTML = result.errorMessage;

            // Update the control as required since it has an invalid value.
            this.outputFileEl.set("required", true);

         } else {

            // Clear any existing error status.
            this.outputFileEl.set("state", "");
            this.outputFileEl.set("message", "");
            this.outputFileMessageEl.innerHTML = "";

            // Make the control optional until it is assigned an invalid value.
            this.outputFileEl.set("required", false);
         }

         // Validate all controls
         this.validate();

         // Update the validation context's "unprocessed" count.
         if (this.validationContext.isSuspended) { this.updateValidationContext(); }

         return result.isValid;
      },

      // Handle a change to the output path control.
      handleOutputPathChange: function (value_) {

         // If we're suspending validation for this control, make it temporarily optional.
         if (this.validationContext.isSuspended) { this.outputPathEl.set("required", false); }

         // This is a huge hack to make the output FILE (not path) control required after it has been initialized.
         this.outputFileEl.set("required", true);

         let result = this.isOutputPathValid(value_);

         if (!result.isValid && !this.validationContext.isSuspended) {
            this.outputPathEl.set("state", "Error");
            this.outputPathEl.set("message", result.errorMessage);
            this.outputPathMessageEl.innerHTML = result.errorMessage;

            // Update the control as required since it has an invalid value.
            this.outputPathEl.set("required", true);

         } else {

            // Clear any existing error status.
            this.outputPathEl.set("state", "");
            this.outputPathEl.set("message", "");
            this.outputPathMessageEl.innerHTML = "";

            // Make the control optional until it is assigned an invalid value.
            this.outputPathEl.set("required", false);
         }

         // Validate all controls
         this.validate();

         // Update the validation context's "unprocessed" count.
         if (this.validationContext.isSuspended) { this.updateValidationContext(); }

         // This is a huge hack to make the output FILE (not path) control required at a later point than when it is initialized.
         this.outputFileEl.set("required", true);

         return result.isValid;
      },

      // Handle a change to the p-value control.
      handlePValueChange: function (value_) {

         let result = this.isPValueValid(value_);

         if (!result.isValid) {
            this.pValueEl.set("state", "Error");
            this.pValueEl.set("message", result.errorMessage);
            this.pValueMessageEl.innerHTML = result.errorMessage;
         } else {

            // Clear any existing error status.
            this.pValueEl.set("state", "");
            this.pValueEl.set("message", "");
            this.pValueMessageEl.innerHTML = "";
         }

         // Validate all controls
         this.validate();

         return result.isValid;
      },

      // Handle a change to the reference segment or the segment checkboxes.
      handleSegmentChange: function () {
         // Nothing to validate if we're not using a FASTA file
         if (this.inputSource !== InputSource.FastaFileID) { return; }

         // Validate the reference segment.
         const result = this.isRefSegmentValid();

         if (!result.isValid) {
            this.refSegmentEl.set("state", "Error");
            this.refSegmentEl.set("message", result.errorMessage);
            this.segmentsMessageEl.innerHTML = result.errorMessage;
         } else {

            // Clear any existing error status.
            this.refSegmentEl.set("state", "");
            this.refSegmentEl.set("message", "");
            this.segmentsMessageEl.innerHTML = "";
         }

         // Validate all controls
         this.validate();
      },

      intakeRerunForm: function () {

         // We are assuming that there's only 1 rerun key in the query string parameters.
         let service_fields = window.location.search.replace('?', '');
         let rerun_fields = service_fields.split('=');
         if (rerun_fields.length < 1) { return; }

         let rerun_key = rerun_fields[1];

         try {
            // Look for an existing job_data object from session storage.
            let sessionStorage = window.sessionStorage;
            if (sessionStorage.hasOwnProperty(rerun_key)) {

               this.form_flag = true;

               // Deserialize the job_data
               let jobData = JSON.parse(sessionStorage.getItem(rerun_key));
               if (jobData) {

                  // Don't display the default values in the page controls.
                  this.displayDefaults = false;

                  // Populate page controls using job data.
                  this.populateFromJobData(jobData);
               }
            }
         } catch (error) {
            console.log(`Error during intakeRerunForm: ${error}`);
         } finally {
            sessionStorage.removeItem(rerun_key);
         }
      },

      // Is this deviation value valid?
      isDeviationValid: function (value_) {

         // Initialize the result
         let result = { isValid: true, errorMessage: null };

         value_ = this.safeTrim(value_);
         if (!value_) {

            // If no value was provided, get the value directly from the control.
            value_ = this.safeTrim(this.deviationEl.get("value"));
            if (!value_) {
               result.isValid = false;
               result.errorMessage = "Enter an integer ≥ 1";
               return result;
            }
         }

         let deviation = parseInt(value_);
         if (isNaN(deviation) || deviation < 1.0) {
            result.isValid = false;
            result.errorMessage = "Enter an integer ≥ 1";
         }

         return result;
      },

      // Is the FASTA file ID valid?
      isFastaFileIdValid: function () {
         return {
            isValid: this.fastaValidation.isValid,
            errorMessage: "" //this.formatFastaErrors()
         }
      },

      // Is the match's regular expression valid?
      /*isMatchRegexValid: function (value_) {

         // Initialize the result
         let result = { isValid: true, errorMessage: null };

         value_ = this.safeTrim(value_);

         // If no value was provided, get the value directly from the control.
         if (!value_) { value_ = this.safeTrim(this.matchRegexEl.get("value")); }

         if (!value_) {
            result.isValid = false;
            result.errorMessage = "Enter a valid regular expression";
         }

         return result;
      },*/

      // Is the output filename valid?
      isOutputFileValid: function (value_) {

         // Initialize the result
         let result = { isValid: true, errorMessage: null };

         value_ = this.safeTrim(value_);

         // If no value was provided, get the value directly from the control.
         if (!value_) { value_ = this.safeTrim(this.outputFileEl.get("value")); }

         if (!value_) {
            result.isValid = false;
            result.errorMessage = "Enter a valid output name";
         }

         return result;
      },

      // Is the output path valid?
      isOutputPathValid: function (value_) {

         // Initialize the result
         let result = { isValid: true, errorMessage: null };

         value_ = this.safeTrim(value_);

         // If no value was provided, get the value directly from the control.
         if (!value_) { value_ = this.safeTrim(this.outputPathEl.get("value")); }

         if (!value_) {
            result.isValid = false;
            result.errorMessage = "Select an output folder";
         }

         return result;
      },

      // Is the p-value valid?
      isPValueValid: function (value_) {

         // Initialize the result
         let result = { isValid: true, errorMessage: null };

         value_ = this.safeTrim(value_);

         // If no value was provided, get the value directly from the control.
         if (!value_) { value_ = this.safeTrim(this.pValueEl.get("value")); }

         let pValue = parseFloat(value_);
         if (isNaN(pValue) || pValue < 0 || pValue > 1.0) {
            result.isValid = false;
            result.errorMessage = "Enter a number between 0 and 1.0";
         }

         return result;
      },

      // Is the reference segment valid?
      isRefSegmentValid: function () {

         // Initialize the result
         let result = { isValid: true, errorMessage: null };

         // Segment validation is only relevant for FASTA input
         if (this.inputSource !== InputSource.FastaFileID) { return result; }

         if (!this.segmentCheckboxes) { throw new Error("Invalid segment checkboxes"); }

         // Get the reference segment for comparison.
         const refSegment = this.refSegmentEl.get("value");

         // Was this segment found in the FASTA input file?
         if (this.fastaValidation.segments && (this.fastaValidation.segments instanceof Map) && !this.fastaValidation.segments.has(refSegment)) {
            result.isValid = false;
            result.errorMessage = `Segment ${refSegment} was not found in the FASTA input file`;
            return result;
         }

         // Make sure the segment selected as the reference segment is checked.
         this.segmentCheckboxes.forEach(checkbox_ => {
            if (!checkbox_.get("checked")) {
               const segment = checkbox_.get("name");
               if (segment == refSegment) {
                  result.isValid = false;
                  result.errorMessage = `${refSegment} should be checked in order to be the reference segment`;
               }
            }
         })

         return result;
      },

      onReset: function () {

         // TODO: Is this necessary?
         this.inherited(arguments);

         // Wait until after the default reset has modified the form controls.
         setTimeout(() => { this.setDefaultValues(); }, 0);

         return true;
      },

      openJobsList: function () {
         Topic.publish('/navigate', { href: '/job/' });
      },

      // Populate page controls using job data.
      populateFromJobData: function (jobData) {

         if (!jobData) { throw new Error("Invalid job data"); }

         // Suspend/skip validation on controls that are required but default to an empty value.
         this.suspendValidation();

         if (jobData.clades_path) { this.cladesPathEl.set("value", jobData.clades_path); }
         if (jobData.deviation) { this.deviationEl.set("value", jobData.deviation); }
         if (jobData.equal_rates) { this.equalRatesEl.set("checked", jobData.equal_rates); }
         if (jobData.inference_method) { this.inferenceMethodEl.set("value", jobData.inference_method); }
         if (jobData.match_regex) { this.matchRegexEl.set("value", jobData.match_regex); }
         if (jobData.match_type) { this.matchTypeEl.set("value", jobData.match_type); }
         if (jobData.no_collapse) { this.noCollapseEl.set("checked", jobData.no_collapse); }
         if (jobData.output_file) { this.outputFileEl.set("value", jobData.output_file); }
         if (jobData.output_path) { this.outputPathEl.set("value", jobData.output_path); }
         if (jobData.p_value) { this.pValueEl.set("value", jobData.p_value); }
         if (jobData.ref_segment) { this.refSegmentEl.set("value", jobData.ref_segment); }
         if (jobData.ref_tree_inference) { this.refTreeInferenceEl.set("value", jobData.ref_tree_inference); }

         // Restore input source and trigger show/hide logic
         if (jobData.input_source) {
            this.inputSource = jobData.input_source;

            if (jobData.input_source === InputSource.FastaFileID) {
               this.input_fasta.checked = true;
               if (jobData.input_fasta_file_id) {
                  this.fastaFileIdEl.set("value", jobData.input_fasta_file_id);
               }
            } else {
               this.input_genome_group.checked = true;
               if (jobData.input_fasta_group_id) {
                  this.genomeGroup.set("value", jobData.input_fasta_group_id);
               }
            }

            // Apply show/hide without triggering re-validation mid-population
            this.onInputChange(null);
         }

         if (jobData.input_source === InputSource.FastaFileID && jobData.segments) {
            const segmentArray = jobData.segments.split(",");

            // Iterate over all segment checkboxes.
            this.segmentCheckboxes.forEach(checkbox_ => {

               // If the segment array contains the checkbox name, checked = true.
               checkbox_.set("checked", segmentArray.includes(checkbox_.get("name")));
            });
         }

         // Wait until the form controls have been modified to de-suspend the validation context.
         setTimeout(() => { this.validationContext.isSuspended = false; }, 0);
         return;
      },

      /*
      // Re-inititalize the example headers and strain names for each match type.
      resetMatchTypeExamples: function () {

         this.matchTypeExamples[MatchType.Default] = {
            header: null,
            identifier: null
         }
         this.matchTypeExamples[MatchType.EPI] = {
            header: null,
            identifier: null
         }
         this.matchTypeExamples[MatchType.Regex] = {
            header: null,
            identifier: null
         }
         this.matchTypeExamples[MatchType.Strain] = {
            header: null,
            identifier: null
         }

         console.log("in resetMatchTypeExamples matchTypeExamples = ", this.matchTypeExamples)
      },*/

      // Re-initialize the FASTA validation data.
      resetValidatedFASTA: function () {
         this.fastaValidation = {
            errors: [],
            exampleHeader: null,
            exampleStrain: null,
            identifiers: {
               expected: 0,
               total: 0,
               valid: 0
            },
            isValid: false,
            notEnoughSegments: 0,
            regexType: null,
            segments: FluSegments,
            sequenceCount: 0,
            status: FastaStatus.NOT_YET_VALIDATED
         }
      },

      resubmit: function () {
         domClass.remove(query('.service_form')[0], 'hidden');
         domClass.remove(query('.appSubmissionArea')[0], 'hidden');
         query('.reSubmitBtn').style('visibility', 'hidden');
      },

      // Safely trim non-null values and return an empty string for a null value.
      safeTrim: function (value_) {
         if (!value_) { return ""; }
         if (typeof value_ === 'string' || value_ instanceof String) { return value_.trim(); }
         return String(value_);
      },

      // Update the form controls with default values.
      setDefaultValues() {

         // Suspend/skip validation on controls that are required but default to an empty value.
         this.suspendValidation();

         // Populate all controls with default values.
         this.cladesPathEl.set("value", "");
         this.deviationEl.set("value", 2);
         this.equalRatesEl.set("value", false);
         this.fastaFileIdEl.set("value", "");
         this.inferenceMethodEl.set("value", InferenceMethod.Local);
         this.matchRegexEl.set("value", "");
         this.matchTypeEl.set("value", MatchType.Default);
         this.noCollapseEl.set("value", true);
         this.outputFileEl.set("value", "");
         this.outputPathEl.set("value", this.defaultPath);
         this.pValueEl.set("value", 0.001);
         this.refSegmentEl.set("value", this.defaultRefSegment);
         this.refTreeInferenceEl.set("value", RefTreeInference.FastTree);

         // Reset input source back to FASTA
         this.inputSource = InputSource.FastaFileID;
         this.input_fasta.checked = true;
         this.input_genome_group.checked = false;

         // Re-apply show/hide state consistent with FASTA mode
         this.fasta_table.style.display = "table";
         this.fastaValidationPanelEl.style.display = "block";
         this.fastaValidationPanelEl.innerHTML = "";
         this.genome_group_table.style.display = "none";
         this.segmentsContainerEl.style.display = "flex";
         this.segmentsMessageEl.style.display = "block";

         // Reset required fields
         this.fastaFileIdEl.set("required", true);
         this.genomeGroup.set("required", false);

         // Reset FASTA validation state
         this.resetValidatedFASTA();

         // Select all segment checkboxes.
         this.segmentCheckboxes.forEach(checkbox_ => {
            checkbox_.set("checked", true);
            checkbox_.set("disabled", false);
         });

         // Wait until the form controls have been modified to de-suspend the validation context.
         setTimeout(() => { this.validationContext.isSuspended = false; }, 0);

         return;
      },

      startup: function() {

         if (this._started) { return; }
         if (this.requireAuth && (window.App.authorizationToken === null || window.App.authorizationToken === undefined)) {
            return;
         }

         this.form_flag = false;

         this.inherited(arguments);

         if (window.App.user) {

            // Get the default path and assign it to the output path element.
            this.defaultPath = WorkspaceManager.getDefaultFolder() || this.activeWorkspacePath;
            this.outputPathEl.set('value', this.defaultPath);
         }

         // Populate the select lists.
         this.inferenceMethodEl.set("options", InferenceMethodOptions);
         this.refSegmentEl.set("options", this.getSegmentOptions());
         this.refTreeInferenceEl.set("options", RefTreeInferenceOptions);

         // Dynamically generate segment controls and add them to the page.
         this.createSegmentControls();

         // Add a click event handler to the container of the segment controls.
         this.segmentsContainerEl.addEventListener("click", (event_) => {

            if (event_.target.nodeName == "INPUT") { return true; }

            // Get the parent DIV and its "data-index" attribute.
            const segmentControl = event_.target.closest("div.treesort--segment-control");

            // Get the data index attribute to determine the associated checkbox.
            const strIndex = segmentControl.getAttribute("data-index");
            if (!strIndex) { return false; }

            const index = parseInt(strIndex);
            if (isNaN(index)) { return false; }

            // Find the checkbox at this index and toggle its value.
            const checkbox = this.segmentCheckboxes[index];
            if (!checkbox) { return false; }

            checkbox.set('checked', !checkbox.get('checked'));
         })

         try {
            // NOTE: this sets this.displayDefaults to false if we are populating the page controls using job data.
            this.intakeRerunForm();

         } catch (error) {
            console.error(error);
         }

         // Should we populate the form controls with default values?
         if (this.displayDefaults) { this.setDefaultValues(); }

         this._started = true;
      },

      // Suspend/skip validation on controls that are required but default to an empty value.
      suspendValidation: function () {

         this.validationContext.isSuspended = true;

         // No controls have been processed yet.
         this.validationContext.unprocessed = this.validationContext.controlCount;
      },

      // During FASTA validation, update the isolate map with this identifier and its segment count.
      // An isolate map has identifiers as keys and segment maps as values. An identifier's segment map
      // has segment names as keys and the number of sequences for that segment as the value.
      updateIsolateMap: function (identifier_, isolateMap_, segment_) {

         let segmentCount = NaN;
         let segments = null;

         // Has this identifier already been added to the map? If so, get its collection of segments.
         if (isolateMap_.has(identifier_)) {
            segments = isolateMap_.get(identifier_);
         }

         if (!segments || segments.size < 1) {

            // The identifier hasn't been added to the isolate map yet, so create a new collection of segments.
            segments = new Map();
            segmentCount = 1;

         } else if (segments.has(segment_)) {

            // If the segment is already in the segment lookup, get and increment its count.
            segmentCount = segments.get(segment_) + 1;

         } else {

            // The identifier has segments but this segment hasn't been added yet.
            segmentCount = 1;
         }

         // Replace the segment's count.
         segments.set(segment_, segmentCount);

         // Replace the identifier's segments.
         isolateMap_.set(identifier_, segments);

         return isolateMap_;
      },

      // Update the list of selectable ref segments.
      updateSegmentOptions: function () {

         // TODO: We should probably display an error if there aren't any segments...
         if (!this.fastaValidation.segments || !(this.fastaValidation.segments instanceof Map) || this.fastaValidation.segments.size < 1) { return; }

         // Get all possible segments for the virus taxon.
         const allSegments = SegmentedViruses[this.virusTaxon].segments;
         if (!allSegments) { throw new Error("Invalid virus segment data"); }

         let options = [];

         // Iterate over all possible segments and add an option if it's in the validatedFASTA data. Note: the reason
         // we're comparing against all segments is the "isDefault" attribute. This could be simplified if we maintain
         // the default segment separately.
         allSegments.forEach((segment_) => {

            if (!this.fastaValidation.segments.has(segment_.name)) { return; }

            let option = {
               label: segment_.name,
               value: segment_.name
            }

            if (segment_.isDefault) {
               option.label += " (default)";
               option.selected = true;
            }

            options.push(option);
         })

         this.refSegmentEl.set("options", options);
      },

      // If we're suspending validation, update the number of unprocessed controls and the "is suspended" flag.
      updateValidationContext: function () {

         // Decrement the number of skipped/processed controls.
         this.validationContext.unprocessed -= 1;

         // If this is the last control that skips validation, reset the count and flag.
         if (this.validationContext.unprocessed < 1) {
            this.validationContext.unprocessed = 0;
            this.validationContext.isSuspended = false;
         }
      },

      // Validate all page controls that require validation.
      validate: function () {

         if (this.demo) {
            this.submitButton.set("disabled", true);
            return true;
         }

         if (this.inherited(arguments)) {

            let isValid = true;

            let result = this.isDeviationValid();
            isValid = isValid && result.isValid;

            if (this.inputSource === InputSource.FastaFileID) {
               // FASTA-only validations
               result = this.isFastaFileIdValid();
               isValid = isValid && result.isValid;

               result = this.isRefSegmentValid();
               isValid = isValid && result.isValid;
            }

            result = this.isOutputFileValid();
            isValid = isValid && result.isValid;

            result = this.isOutputPathValid();
            isValid = isValid && result.isValid;

            result = this.isPValueValid();
            isValid = isValid && result.isValid;

            if (isValid) {
               this.submitButton.set("disabled", false);
               return true;
            }
         }

         this.submitButton.set("disabled", true);
         return false;
      },

      // Validate the format of the deflines/headers in the FASTA input file.
      validateFASTA: function (fasta_) {

         /*
         FastTree requirements for the FASTA input file (from https://morgannprice.github.io/fasttree/)
         - The characters ":,()" are not allowed in sequence names. If any of these characters are present, FastTree will fail to parse the resulting tree.
         - By default, any text after the first space on a description line will be treated as a comment and will be ignored.
           For example, the line ">Ecoli arcA protein" is treated as introducing a sequence named "Ecoli". Use the -quote option to change this behavior,
           or replace spaces with underscores.
         - Each description line must be under 5,000 characters long, but sequence lines can be any length.
         */

         // Re-initialize the FASTA validation results that will be populated by this function.
         this.fastaValidation = new FastaValidation();

         if (!fasta_) {

            // Update the validation results and exit.
            this.fastaValidation.errors.push("The FASTA file is empty");
            this.fastaValidation.isValid = false;
            this.fastaValidation.status = FastaStatus.EMPTY_FASTA;
            return false;
         }

         // Isolate maps for each identifier type.
         // - An isolate map has identifiers as keys and segment maps as values.
         // - An identifier's segment map has segment names as keys and the number of sequences for that segment as the value.
         const epiIslIsolates = new Map();
         const fastaIdIsolates = new Map();
         const prePipeIsolates = new Map();
         const sequenceIdIsolates = new Map();
         const strainNameIsolates = new Map();

         //------------------------------------------------------------------------------------------------------------
         // The actual FASTA validation starts here
         //------------------------------------------------------------------------------------------------------------

         // Iterate over all header lines.
         for (const header of fasta_.match(/^>([^\n]*)\r?\n/gm)) {

            if (!header || header.length < 1) {
               this.fastaValidation.counts.invalidSequences += 1;
               continue;
            }

            this.fastaValidation.counts.totalSequences += 1;

            //------------------------------------------------------------------------------------------------------------
            // Look for identifier types
            //------------------------------------------------------------------------------------------------------------

            // The default id in a FASTA header
            const fastaIdMatch = header.match(this.REGEX_JS.FASTA_ID);
            const fastaID = (!fastaIdMatch || fastaIdMatch.length < 2 || !fastaIdMatch[1])
               ? null
               : this.safeTrim(fastaIdMatch[1]);

            // A GISAID ID that starts with EPI_ISL.
            const epiIslMatch = header.match(this.REGEX_JS.EPI_ISL_ID);
            const epiIslID = (!epiIslMatch || epiIslMatch.length < 2 || !epiIslMatch[1])
               ? null
               : this.safeTrim(epiIslMatch[1]);

            // Everything to the left of the first pipe symbol.
            const prePipeMatch = header.match(this.REGEX_JS.PRE_PIPE_ID);
            const prePipeID = (!prePipeMatch || prePipeMatch.length < 2 || !prePipeMatch[1])
               ? null
               : this.safeTrim(prePipeMatch[1]);

            // A BV-BRC sequence ID
            const sequenceIdMatch = header.match(this.REGEX_JS.BV_BRC_SEQUENCE_ID);
            const sequenceID = (!sequenceIdMatch || sequenceIdMatch.length < 2 || !sequenceIdMatch[1])
               ? null
               : this.safeTrim(sequenceIdMatch[1]);

            // A standard Influenza strain name
            const strainNameMatch = header.match(this.REGEX_JS.STRAIN_NAME_ID);
            const strainNameID = (!strainNameMatch || strainNameMatch.length < 2 || !strainNameMatch[1])
               ? null
               : this.safeTrim(strainNameMatch[1]);


            // Uncomment this to display all possible identifiers parsed from the header.
            //console.log(`fastaID = ${fastaID || "-"}, epi = ${epiIslID || "-"}, prePipe = ${prePipeID || "-"}, sequence ID = ${sequenceID || "-"}, strain = ${strainNameID || "-"}`)

            // Look for a segment name.
            let segMatch = header.match(this.REGEX_JS.SEGMENT);
            let segment = (!segMatch || segMatch.length < 2 || !segMatch[1])
               ? null
               : (this.safeTrim(segMatch[1])).toUpperCase();

            if (!segment || !FluSegments.includes(segment)) {
               this.fastaValidation.counts.invalidSegments += 1;
               segment = null; // For easier comparison later on.
            }

            // Look for a date.
            let dateMatch = header.match(this.REGEX_JS.DATE);
            let date = (!dateMatch || dateMatch.length < 2 || !dateMatch[1])
               ? null
               : this.safeTrim(dateMatch[1]);

            // TODO: we could also make sure the date string is a valid date.
            if (!date) {
               this.fastaValidation.invalidDates += 1;
               date = null;
            }

            if (!segment || !date || (!fastaID && !epiIslID && !prePipeID && !sequenceID && !strainNameID)) {
               this.fastaValidation.counts.invalidSequences += 1;
               continue;
            }

            // This header is valid.
            this.fastaValidation.counts.validSequences += 1;

            // Update the segment name map.
            let segmentCount = this.fastaValidation.segments.get(segment) || 0;
            this.fastaValidation.segments.set(segment, segmentCount + 1);

            // Update the isolate maps with the identifier and segment count.
            if (fastaID) {
               this.updateIsolateMap(fastaID, fastaIdIsolates, segment);
               this.fastaValidation.addExampleHeader(header, IdentifierType.FastaID, fastaID);
            }
            if (epiIslID) {
               this.updateIsolateMap(epiIslID, epiIslIsolates, segment);
               this.fastaValidation.addExampleHeader(header, IdentifierType.EPI_ISL, epiIslID);
            }
            if (prePipeID) {
               this.updateIsolateMap(prePipeID, prePipeIsolates, segment);
               this.fastaValidation.addExampleHeader(header, IdentifierType.PrePipe, prePipeID);
            }
            if (sequenceID) {
               this.updateIsolateMap(sequenceID, sequenceIdIsolates, segment);
               this.fastaValidation.addExampleHeader(header, IdentifierType.SequenceID, sequenceID);
            }
            if (strainNameID) {
               this.updateIsolateMap(strainNameID, strainNameIsolates, segment);
               this.fastaValidation.addExampleHeader(header, IdentifierType.StrainName, strainNameID);
            }
         }

         // At this point, we have processed all of the FASTA headers and have 1) a count of valid, invalid, and total headers,
         // 2) segment counts for each identifier, and 3) a list of all segments with sequences.

         // We can now calculate the total number of expected isolates based on the number of unique segment names and the total number of sequences.
         const expectedIsolates = Math.floor(this.fastaValidation.counts.totalSequences / this.fastaValidation.segments.size);
         this.fastaValidation.counts.expectedIsolates = expectedIsolates;

         // There needs to be at least this number of isolates to be considered valid.
         this.fastaValidation.minimumValidIsolates = Math.floor(this.settings.FASTA_ERROR_THRESHOLD * expectedIsolates);

         // Any more than this number of isolates is considered significant (not a minor error).
         this.fastaValidation.maxInvalidIsolates = Math.floor((1.0 - this.settings.FASTA_ERROR_THRESHOLD) * expectedIsolates);


         // Create a map of isolate maps as the parameter for the findBestIsolateMap function.
         const isolateMaps = new Map([
            [IdentifierType.EPI_ISL, epiIslIsolates],
            [IdentifierType.FastaID, fastaIdIsolates],
            [IdentifierType.PrePipe, prePipeIsolates],
            [IdentifierType.SequenceID, sequenceIdIsolates],
            [IdentifierType.StrainName, strainNameIsolates]
         ]);

         // Evaluate the isolate maps to determine which one is the best match for the FASTA file.
         const bestEvaluation = this.findBestIsolateMap(isolateMaps);

         // Update the FASTA validation object using the best evaluation.
         if (bestEvaluation != null) {
            this.fastaValidation.evaluation = bestEvaluation;
            this.fastaValidation.identifierType = bestEvaluation.identifierType;
            this.fastaValidation.isValid = bestEvaluation.isValid;

            // Use the identifier type to select a match type and Python regex. Note that
            // some match types have an implicit regex that is provided by TreeSort.
            switch (bestEvaluation.identifierType) {
               case IdentifierType.EPI_ISL:
                  this.fastaValidation.matchType = MatchType.EPI;
                  this.fastaValidation.regex = "";
                  break;
               case IdentifierType.FastaID:
                  this.fastaValidation.matchType = MatchType.Default;
                  this.fastaValidation.regex = "";
                  break;
               case IdentifierType.PrePipe:
                  this.fastaValidation.matchType = MatchType.Regex;
                  this.fastaValidation.regex = this.REGEX_PYTHON.prePipeID;
                  break;
               case IdentifierType.SequenceID:
                  this.fastaValidation.matchType = MatchType.Regex;
                  this.fastaValidation.regex = this.REGEX_PYTHON.BV_BRC_SEQUENCE_ID;
                  break;
               case IdentifierType.StrainName:
                  this.fastaValidation.matchType = MatchType.Strain;
                  this.fastaValidation.regex = "";
                  break;
            }

            this.fastaValidation.status = bestEvaluation.status;

            // Update the correct/invalid counts based on the evaluation.
            // TODO this.fastaValidation.counts.
            console.log(this.fastaValidation)

         } else {
            // TODO: populate this.fastaValidation using defaults or a failed evaluation.
            return false;
         }

         if (!this.fastaValidation.isValid) {
            return false;
         }

         //------------------------------------------------------------------------------------------------------------
         // This is the end of actual FASTA validation. Next we will assess the results and formulate error messages.
         //------------------------------------------------------------------------------------------------------------

         // Disable checkboxes for segments not found in the FASTA file.
         this.segmentCheckboxes.forEach(checkbox_ => {
            const segment = checkbox_.get("name");
            if (!this.fastaValidation.segments.has(segment)) {
               checkbox_.set("checked", false);
               checkbox_.set("disabled", true);
            } else {
               checkbox_.set("checked", true);
               checkbox_.set("disabled", false);
            }
         })

         // Update the list of selectable ref segments.
         this.updateSegmentOptions();

         // Validate the ref segment.
         this.handleSegmentChange();

         // Set the match type.
         this.matchTypeEl.set("value", this.fastaValidation.matchType);

         // Set the matchRegexEl
         this.matchRegexEl.set("value", this.fastaValidation.regex);

         return true;
      },

      onInputChange: function (event_) {
         // Reset required state on both inputs before re-applying
         this.fastaFileIdEl.set("required", false);
         this.genomeGroup.set("required", false);

         if (this.input_fasta.checked == true) {
            this.inputSource = InputSource.FastaFileID;

            // Show FASTA controls
            this.fasta_table.style.display = "table";
            this.fastaValidationPanelEl.style.display = "block";

            // Hide genome group controls
            this.genome_group_table.style.display = "none";

            // Only FASTA input is required
            this.fastaFileIdEl.set("required", true);

            // Re-enable segment checkboxes and validation panel
            this.segmentsContainerEl.style.display = "flex";
            this.segmentsMessageEl.style.display = "block";

            // Restore segment checkbox state based on whether we have a previously validated FASTA file.
            if (this.validatedFASTA.isValid) {
               // Valid file — restore segments to match what was in the file
               this.segmentCheckboxes.forEach(checkbox_ => {
                  const segment = checkbox_.get("name");
                  const inFile = this.validatedFASTA.segments.includes(segment);
                  checkbox_.set("checked", inFile);
                  checkbox_.set("disabled", !inFile);
               });

               this.updateSegmentOptions();
               this.handleSegmentChange();
            } else {
               // Invalid file or no file — reset segments to clean state
               // Summary HTML is either already showing the error, or empty — either way leave it alone
               this.segmentCheckboxes.forEach(checkbox_ => {
                  checkbox_.set("checked", true);
                  checkbox_.set("disabled", true);
               });

               this.refSegmentEl.set("options", this.getSegmentOptions());
               this.refSegmentEl.set("value", this.defaultRefSegment);
               this.segmentsMessageEl.innerHTML = "";
               this.refSegmentEl.set("state", "");
               this.refSegmentEl.set("message", "");
            }
         } else if (this.input_genome_group.checked == true) {
            this.inputSource = InputSource.GenomeGroup;

            // Hide FASTA controls
            this.fasta_table.style.display = "none";
            this.fastaValidationPanelEl.style.display = "none";

            // Show genome group controls
            this.genome_group_table.style.display = "table";
            // Only genome group input is required
            this.genomeGroup.set("required", true);

            // Segments panel is irrelevant for genome group — hide it
            this.segmentsContainerEl.style.display = "flex";
            this.segmentsMessageEl.style.display = "block";

            this.segmentCheckboxes.forEach(checkbox_ => {
               checkbox_.set("checked", true);
               checkbox_.set("disabled", false);
            });

            // Reset ref segment dropdown to full list and clear any error state from FASTA mode
            this.refSegmentEl.set("options", this.getSegmentOptions());
            this.refSegmentEl.set("value", this.defaultRefSegment);
            this.segmentsMessageEl.innerHTML = "";
            this.refSegmentEl.set("state", "");
            this.refSegmentEl.set("message", "");
         }

         if (!event_) {
            this.validate();
         }
      }

   });
});
