# Run in a Conda environment with chemdataextractor=1.3.0

import glob
import json
import chemdataextractor
from chemdataextractor import Document
from chemdataextractor.nlp.tokenize import ChemWordTokenizer

def organic_linker_phrase(sentence_text):
    '''
    This identifies when there is an organic linker decomposition phrase.

    Parameters 
    ----------
    sentence_text : str
        The sentence to be analyzed.

    Returns
    -------
    linker_decomposed: bool
        Boolean indicating whether the current sentence concerns linker decomposition.

    '''
    if (('decomposition of the organic' in sentence_text) or ('decomposition of the linker' in sentence_text) 
        or ('decomposition of the linker' in sentence_text) or ('linker combustion' in sentence_text)):
        linker_decomposed = True
    else:
        linker_decomposed = False
    return linker_decomposed

def check_bad_kw(sentence_text):
    '''
    This identifies when a keyword is identified for the wrong reason.
    For instance, decomposition can occur on the guest or the solvent, and we want to root out those false positives.

    Parameters 
    ----------
    sentence_text : str
        The sentence to be analyzed.

    Returns
    -------
    is_bad: bool
        Boolean indicating whether we have a keyword identified for a wrong reason.

    '''
    is_bad = False
    if (('decomposition product' in sentence_text) or ('solvent decomposition' in sentence_text) or ('guest decomposition' in sentence_text)
        or ('solvent decompose' in sentence_text) or ('guest decompose' in sentence_text)):
        is_bad = True
    if ('stable' in sentence_text) and ('homogeneous catalyst' in sentence_text):
        is_bad = True
    return is_bad

# Code assumes corpus has folders in it that correspond to journals/DOI prefixes.
# And that these folders, in turn, contain HTML files.
corpus_dir = 'path_to_corpus'

# We also start the dictionary that we will fill up by manuscript. 
# Keys will be filenames (journal+article), values will be dictionaries of information about a given article.
water_keyword_dict = {}

#### Next, we define keywords.

# These words/prefixes indicate stability.
single_word_stable = ['crystallin', 'durab', 'insoluble', 'intact', 'integrity',
 'maintain', 'microporosit', 'porosit', 'preserv', 'resist', 'retain', 'robust', 
 'stabilit', 'stable', 'tolerat', 'unaltered', 'unchange']

# These words/prefixes indicate instability.
single_word_instability = ['amorph', 'blockage', 'collaps', 'compromis', 'decompos',
 'deconstruct', 'deform', 'degrad', 'destroy', 'deteriorat', 'instability',
 'sensitiv', 'unstable'] # hydroly is for hydrolysis, hydrolyzed, etc.

# These words/prefixes indicate solvent activation, or a reaction.
single_word_solvent = [
'activat', 'atom', 'capillary', 'dehydrat', 'electrolyte', 'eliminat', 
'evacuat', 'react', 'remov', 'solvate', 'synthesi',
]

# These words/prefixes indicate water.
single_word_water = ['aqueous', 'h2o', 'humid', 'hydrothermal', 'moist', 'steam', 'water'] 

# These words indicate a sentence only concerns a test, and is not making an actual statement about stability.
single_word_test = ['assess', 'describ', 'evaluate', 'examin', 'investigat', 'probe', 'quantif', 'test']

# Other words we want to skip. Indicate a statement about article content, or a reference to prior work.
context_phrase = [
"'s study", 'et al.', 'few mofs', 'has been proved', 'has been shown', 'in general', 'known', 
'literature', 'majority of mofs', 'most mofs', 'performed', 'previous work', 'previously shown', 
'prior work', 'reported', 'studies', 'the study by', 'that study', 'was checked', 'were studied',
]

# More phrases to skip
words_to_skip = ['decomposition temperature', 'water adsorption', 'will have to']

### End of keyword definition.

# This list will keep track of all articles that contain a sentence with a water keyword and a stability/instability keyword.
hit_articles = []

html_files = glob.glob(f'{corpus_dir}/*/*.html')

for _i, html_file in enumerate(html_files):
    print(f'\nHTML {_i+1} out of {len(html_files)}')
    html_segmented = html_file.split('/')
    journal = html_segmented[-2]
    article = html_segmented[-1]
    print(f'article is {journal}/{article}')
    print('--------')
    filename = journal+'/'+article
    filename = filename.replace('.html', '')

    f = open(f'{corpus_dir}/{filename}.html', 'rb')
    try:
        doc = Document.from_file(f)
    except:
        # Failed to read document. Skip this HTML file.
        continue

    # Use Chem Data Extractor to tokenize the sections.
    cwt = ChemWordTokenizer()

    # The variables below are cleared before each HTML is analyzed.
    # Defining some running sums.
    header_counter = 0          # Will keep track of the number of sections.
    sent_counter = 0            # Will keep track of the number of sentences.
    length_counter = 0          # Will keep track of the number of characters.
    header_list = []            # Will keep track of the heading names.
    num_abstract_sentences = 0  # For some articles, the abstract header will apply for most of the text in the article. 
                                # To account for this, after one chunk of abstract, I will allow for abstract sentence examination.

    title = None
    intro_found = False
    search_results = [] # This list will be populated with dictionaries.
    current_heading = None
    instant_quit = False
    skip_current_section = False
    reached_abstract = False # Want to ignore everything before the abstract, in terms of counting sentences and characters.

    for elem in doc.elements:
        if instant_quit:
            break

        # First store the title.
        if isinstance(elem,chemdataextractor.doc.text.Title):
            title = elem.text
            continue
        # This if statement addresses the case of a Heading.
        if isinstance(elem,chemdataextractor.doc.text.Heading):
            if 'abstract' in elem.text.lower():
                reached_abstract = True  
                current_heading = 'abstract'
            # Look for the headers that may not be relevant (e.g., supporting info, supplementary info, citations, etc.).
            if (('reference' in elem.text.lower()) or ('crossref' in elem.text.lower()) or ('citation' in elem.text.lower()) or 
                ('citing' in elem.text.lower()) or ('supporting' in elem.text.lower()) or ('supplementary' in elem.text.lower()) or 
                ('cited by' in elem.text.lower()) or ('abstract' in elem.text.lower()) or ('broader context' in elem.text.lower()) or 
                ('acknowledge' in elem.text.lower())):
                skip_current_section = True
            # Check to see if an introduction exists.
            elif 'intro' in elem.text.lower():
                intro_found = True
                current_heading = 'intro'
                for i, sentence in enumerate(elem.sentences):
                    sent_counter += 1
                    length_counter += len(sentence.text)
            else: 
                current_heading = None
                skip_current_section = False
            header_list.append(elem.text)
            header_counter += 1

        # elifs below address the case of Paragraphs.
        if isinstance(elem,chemdataextractor.doc.text.Paragraph) and (current_heading == 'abstract') and (num_abstract_sentences <= 10):
            for i, sentence in enumerate(elem.sentences):
                num_abstract_sentences += 1
        elif isinstance(elem,chemdataextractor.doc.text.Paragraph) and (skip_current_section) and (current_heading != 'abstract'): 
            # Move on to next document element.
            continue 
        elif isinstance(elem,chemdataextractor.doc.text.Paragraph) and (current_heading=='intro'):
            # Do not assign stability labels for sentences in a labeled intro section.
            for i, sentence in enumerate(elem.sentences):
                sent_counter += 1
                length_counter += len(sentence.text)
        # If heading is abstract, and an abstract element has been seen already, will get sent here.
        elif isinstance(elem,chemdataextractor.doc.text.Paragraph) and (reached_abstract): 
            if ('ARTICLE SECTIONS' in elem.text) or (elem.text == 'Jump To'):
                continue
            for sentence in elem.sentences:
                water_check, stable_check, instability_check= (None, None, None)

                # For each sentence, first check for false positive phrases.
                sentence_text_unmodified = sentence.text
                sentence_text = sentence.text.lower() # Casting to lowercase.
                fake = check_bad_kw(sentence.text)
                linker_bool = organic_linker_phrase(sentence_text)
                if (fake or linker_bool):
                    # Skip if any of the phrases are false positives.
                    sent_counter += 1
                    length_counter += len(sentence_text)
                    continue
                if 'cited by' in sentence_text or 'articles citing this one' in sentence_text or 'wiley research de&i statement and publishing policies' in sentence_text or 'most electronic supporting information files are available without a subscription to acs web editions' in sentence_text:
                    instant_quit = True
                    # Want to end article analysis to prevent sentence counter from going too high in case 40% cutoff is used.
                    break 

                ### Next, check for the keywords we would care about.
                water_check = [val for val in single_word_water if any(word.startswith(val) for word in sentence_text.split())]
                stable_check = [val for val in single_word_stable if any(word.startswith(val) for word in sentence_text.split())]
                instability_check = [val for val in single_word_instability if any(word.startswith(val) for word in sentence_text.split())]
                solvent_check = [val for val in single_word_solvent if any(word.startswith(val) for word in sentence_text.split())]
                test_check = [val for val in single_word_test if any(word.startswith(val) for word in sentence_text.split())]
                context_check = [val for val in context_phrase if val in sentence_text]
                skip_check = [val for val in words_to_skip if val in sentence_text]

                # Removing certain words in test_check.
                if 'examin' in test_check and 'examination' in sentence_text:
                    test_check.remove('examin')

                if len(solvent_check) > 0 or len(test_check) > 0 or len(context_check) > 0 or len(skip_check) > 0:
                    sent_counter += 1
                    length_counter += len(sentence_text)
                    # Move on to next sentence; do not want to look at current one.
                    continue 

                ### Next, applying specific checks for combinations of water and stability words. 
                if len(water_check) == 0: 
                    # This sentence does not have to do with water.
                    sent_counter += 1
                    length_counter += len(sentence_text)
                    continue 
                elif (len(instability_check) == 0) and (len(stable_check) == 0):
                    # If we do not have any words that are stable keywords or instability keywords, continue. We cannot determine stability.
                    sent_counter += 1
                    length_counter += len(sentence_text)
                    continue
                else: 
                    # Have at least one water word, and one stability word.
                    # If article is not already in the list hit_articles, append it.
                    # Articles in this list will be analyzed manually.
                    if filename not in hit_articles:
                        hit_articles.append(filename)

                    # This is a case where both water and stability info present.
                    search_results.append({
                        'title': title,
                        'sentence': sentence.text, 
                        'sentence_counter': sent_counter,
                        'stability_keywords': stable_check,
                        'instability_keywords': instability_check,
                    })
                    sent_counter += 1
                    length_counter += len(sentence_text)

    # If no introduction section was found, then exclude the first 40% of the article.
    if not intro_found:
        sentence_count_cutoff = sent_counter*0.40
        search_results = [i for i in search_results if i['sentence_counter'] > sentence_count_cutoff]

    if not reached_abstract:
        print(f'never reached abstract for {filename}')

    # Next, store the data in a dictionary. Each article has one dictionary associated with it.
    info_dict = {
    'intro': intro_found, 'num_sections': header_counter, 'sections': header_list,
    'num_sentences': sent_counter, 'num_char': length_counter, 'search_results': search_results,
    }
    water_keyword_dict[filename] = info_dict

with open('corpus_water_scan.json','w') as f:
    json.dump(water_keyword_dict, f)

print(f'The number of hit_articles is {len(hit_articles)}, out of {len(html_files)} total.')
