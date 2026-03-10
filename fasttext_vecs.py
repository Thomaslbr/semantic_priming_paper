# -*- coding: utf-8 -*-
"""
Created on Thu May 23 15:50:05 2024

@author: tlieber
"""

import fasttext
import os as os
import numpy as np

pwd = os.getcwd() # no clue
# wd =  "C:/Users/tlieber/downloads/Semantic priming study/"
wd = "/home/tlieber/tlieber/" # set working directory

# setup file path to model bin and vec
model_bin = wd + "crawl-300d-2M-subword.bin" 
model_vec = wd + "crawl-300d-2M-subword.vec"
model = fasttext.load_model(model_bin)

# function for loading in the words
def read_words_from_file(file_path):
	with open(file_path, 'r') as file:
		cleaned_words = [line.strip().strip('"') for line in file]
	return cleaned_words


def return_semantic_vectors(file_path, save_path):
    
    # load in the words for which the semantic vectors will be computed
    words = read_words_from_file(file_path)

    # setup matrix with the same amount of rows as words and 300 columns, which are the dimensions of the semantic vectors
    semantic_vectors = np.zeros(shape=(len(words),300))

    # per word: create semantic vector and store the semantic vector in the matrix that was setup in the previous step
    for i in range(0,len(words)):
        # print(i)
        print(words[i])
        semantic_vectors[i] = model.get_word_vector(words[i])

    # save the semantic vectors    
    np.savetxt(save_path, semantic_vectors, delimiter=",")


return_semantic_vectors(file_path = wd + "unique_words_SP.txt", save_path = wd + "semantic_vectors_pt.csv")
return_semantic_vectors(file_path = wd + "frequent_words.txt", save_path = wd + "subtlex_semantic_vectors.csv")
