# -*- coding:utf-8 -*-
"""
rmreverse.py: Module for removing reverse reactions based on preset time ranges and reaction types.
"""

import pandas as pd
import ast
from collections import Counter


def countlist(list1, rmdup=True, itemtype='tuple'):
    """
    Count elements in a list and remove elements with reversed order.

    Args:
        list1: Items to count
        rmdup: Remove duplicates
        itemtype: 'tuple', 'list', 'reaction', 'reactionsmile','phase_change'
    """
    connect = {'reaction': ' -> ', 'reactionsmile': '>>', 'phase_change': ' -> '}
    if itemtype in ['reaction', 'reactionsmile', 'phase_change']:
        list1 = [(item.split(connect[itemtype])[0], item.split(connect[itemtype])[1]) for item in list1]
    
    counts = Counter(list1)
    # Initialize an empty dictionary to store the results
    result = {}
    # Iterate over key-value pairs in Counter
    for key, value in counts.items():
        # If (key[1], key[0]) is also in Counter and values are not equal
        if ((key[1], key[0]) in counts and key[0] != key[1]) & rmdup:
            diff = counts[key] - counts[(key[1], key[0])]
            if diff > 0:
                result[key] = diff
            elif diff < 0:
                result[(key[1], key[0])] = -diff
            else:
                pass
        elif (key[0] == key[1]) & rmdup:
            if counts[key] % 2 == 1:
                result[key] = 1
            else:
                pass
        else:
            result[key] = counts[key]
    
    if itemtype in ['reaction', 'reactionsmile', 'phase_change']:
        return {connect[itemtype].join(key): value for key, value in result.items()}
    else:
        return result


def rmreverse(df, type0='reaction'):
    """
    Remove reverse reactions.

    Args:
        df: DataFrame containing reaction data
        type0: Type of reaction to filter ('reaction', 'reactionsmile', or 'phase_change')
    """
    if type0 not in ['reaction', 'reactionsmile', 'phase_change']:
        print('# Warning: filtertype must be reaction, reactionsmile, or phase_change!')
        return df
    else:
        # Sort list and change it to tuple
        try:
            df['idlist'] = df['idlist'].apply(eval).apply(lambda x: tuple(sorted(x)))
        except:
            df['idlist'] = df['idlist'].apply(lambda x: tuple(sorted(x)))
        
        if type0 == 'phase_change':
            dfother = df[df['reactiontype'] != 'phase']
            df = df[df['reactiontype'] == 'phase']
        
        dfall = pd.DataFrame()
        idlistlist = df['idlist'].unique()
        
        for idlist in idlistlist:
            df0 = df[df['idlist'] == idlist]
            reactionlist = df0[type0].tolist()
            count0 = countlist(reactionlist, True, type0)
            df2 = pd.DataFrame()
            
            for key, value in count0.items():
                # Get the last 'value' rows for each reaction type
                df1 = df0[df0[type0] == key].tail(value)
                df2 = pd.concat([df2, df1])
            
            dfall = pd.concat([dfall, df2])
        
        if type0 == 'phase_change':
            dfall = pd.concat([dfall, dfother])
        
        if len(dfall) > 0:
            return dfall.sort_values(by='frame').reset_index(drop=True)
        
        return dfall


def rmreverse_timerange(df, type0='reaction', timerange=None):
    """
    Remove reverse reactions within a specific time range.

    Args:
        df: DataFrame containing reaction data
        type0: Type of reaction to filter ('reaction', 'reactionsmile', or 'phase_change')
        timerange: Time range to filter [start_time, end_time] in ps, or None for full range
    """
    if timerange is None or timerange == '' or timerange == []:
        # Apply rmreverse to the full dataset
        return rmreverse(df, type0)
    else:
        # Validate timerange format
        if not isinstance(timerange, list) or len(timerange) != 2:
            print("# Warning: timerange must be a list of two values [start_time, end_time] or None!")
            return df
        
        # Filter data within the specified time range
        start_time, end_time = timerange
        df_filtered = df[(df['time'] >= start_time) & (df['time'] <= end_time)]
        
        # Apply rmreverse to the filtered data
        df_filtered_cleaned = rmreverse(df_filtered, type0)
        
        # Keep reactions outside the time range as they are
        df_outside_range = df[(df['time'] < start_time) | (df['time'] > end_time)]
        
        # Combine results
        result_df = pd.concat([df_filtered_cleaned, df_outside_range], ignore_index=True)
        result_df = result_df.sort_values(by='frame').reset_index(drop=True)
        
        return result_df


if __name__ == "__main__":
    print("rmreverse module - removes reverse reactions based on time range and reaction type")